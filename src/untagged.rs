//! The sample's baseline share of reads without an HP tag, measured once before genotyping.
//!
//! At a normal locus the untagged reads are a random draw of both alleles, so their share is
//! close to this baseline. A long expansion breaks that: its reads end clipped at the repeat or
//! split into supplementary alignments, and what still aligns is often too short to cover the
//! heterozygous variants the phaser tags with. A locus where untagged reads are far more common
//! than the baseline, and they are clipped past the called alleles, is a phased call that
//! missed an allele (see `genotype::untagged_conflict`).
//!
//! The share differs a lot between samples (read length, chemistry, phaser), which is why it is
//! measured rather than assumed. Fixed windows keep it deterministic.

use log::{info, warn};
use rust_htslib::bam::{self, Read};

const WINDOW: u64 = 10_000;
/// Window positions along each autosome, as fractions of its length.
const POSITIONS: [f64; 4] = [0.2, 0.4, 0.6, 0.8];
/// Below this many reads the share is too noisy to use.
const MIN_READS: usize = 500;
/// Used when the share cannot be measured (e.g. targeted data, or a reference without
/// autosomes): on the high side of whole-genome ONT phasing, so the trigger stays conservative.
pub const DEFAULT_BASELINE: f64 = 0.2;

/// The fraction of primary alignments with MAPQ >= `mapq` that carry no HP tag, over windows
/// spread across the autosomes; [`DEFAULT_BASELINE`] when too few reads are found.
pub fn untagged_baseline(bamf: &str, fasta: &str, mapq: u8) -> f64 {
    let mut bam = crate::parse_bam::create_bam_reader(bamf, fasta);
    let header = bam.header().clone();
    let autosomes: Vec<(u32, u64)> = (1..=22)
        .filter_map(|i| {
            [format!("chr{i}"), i.to_string()].iter().find_map(|n| {
                let tid = header.tid(n.as_bytes())?;
                Some((tid, header.target_len(tid)?))
            })
        })
        .collect();

    let (mut reads, mut untagged) = (0usize, 0usize);
    let mut record = bam::Record::new();
    for &(tid, len) in &autosomes {
        for frac in POSITIONS {
            let start = (len as f64 * frac) as u64;
            if bam.fetch((tid, start, start + WINDOW)).is_err() {
                continue;
            }
            while let Some(Ok(())) = bam.read(&mut record) {
                if record.is_unmapped()
                    || record.is_secondary()
                    || record.is_supplementary()
                    || record.is_duplicate()
                    || record.is_quality_check_failed()
                    || record.mapq() < mapq
                {
                    continue;
                }
                reads += 1;
                if record.aux(b"HP").is_err() {
                    untagged += 1;
                }
            }
        }
    }
    if reads < MIN_READS {
        warn!(
            "Only {reads} reads in the windows used to measure the share of untagged reads; \
             assuming {DEFAULT_BASELINE} for the untagged-read check"
        );
        return DEFAULT_BASELINE;
    }
    let share = untagged as f64 / reads as f64;
    info!("{:.1}% of {reads} sampled reads carry no HP tag", share * 100.0);
    share
}
