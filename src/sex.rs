//! `--haploid infer`: decide which sex chromosomes are haploid from read depth.
//!
//! The depth of chrX and chrY is compared to the autosomal depth over a few dozen small
//! windows, fetched through the index, so this costs seconds rather than a pass over the
//! file (`samtools idxstats` would be instant for BAM, but has no counts for CRAM). Each
//! chromosome is judged on its own, so besides XX and XY it also gets X0 (chrX haploid, no
//! chrY) and XXY (chrX diploid, chrY haploid) right.
//!
//! Windows avoid the ends of chrX, where the pseudoautosomal regions sit in every assembly
//! (PAR1 within the first 2.8 Mb, PAR2 within the last 0.4 Mb of 150+ Mb), and reads below
//! MAPQ 20 are ignored, which keeps out reads that cannot be told apart between X and Y.

use log::{info, warn};
use rust_htslib::bam::{self, Read, ext::BamRecordExtensions};

const WINDOW: u64 = 50_000;
const MIN_MAPQ: u8 = 20;
/// chrX at or below this fraction of the autosomal depth is called haploid: one copy is
/// expected at 0.5, two at 1.0.
const X_HAPLOID_BELOW: f64 = 0.75;
/// Between these, the call is made but flagged (mosaicism, contamination, odd coverage).
const X_AMBIGUOUS: (f64, f64) = (0.6, 0.9);
/// A chrY window counts as covered above this fraction of the autosomal depth.
const Y_WINDOW_COVERED: f64 = 0.2;
/// chrY is called present when at least this fraction of its windows is covered. Much of
/// chrY is ampliconic or heterochromatic and lacks uniquely mapped reads even in XY samples,
/// so a median would be unreliable; the X-degenerate regions alone cover well above this.
const Y_PRESENT_FRACTION: f64 = 0.2;
/// Below this autosomal depth the ratios are too noisy to call.
const MIN_AUTOSOMAL_DEPTH: f64 = 2.0;

/// The verdict of the depth comparison, kept apart from the I/O so it can be tested.
#[derive(Debug, PartialEq)]
pub struct SexChromosomes {
    pub x_haploid: bool,
    pub y_present: bool,
}

pub fn decide(x_ratio: f64, y_covered_fraction: Option<f64>) -> SexChromosomes {
    SexChromosomes {
        x_haploid: x_ratio < X_HAPLOID_BELOW,
        y_present: y_covered_fraction.is_some_and(|f| f >= Y_PRESENT_FRACTION),
    }
}

/// Infer the `--haploid` list for this sample: the names of the sex chromosomes, as the
/// header spells them, that carry a single copy. `None` if neither does.
pub fn infer_haploid(bamf: &str, fasta: &str) -> Option<String> {
    let mut bam = crate::parse_bam::create_bam_reader(bamf, fasta);
    if bamf.ends_with(".cram") {
        // only position, span and flags are needed: skip decoding sequence, qualities and tags
        bam.set_cram_options(
            hts_sys::hts_fmt_option_CRAM_OPT_REQUIRED_FIELDS,
            hts_sys::sam_fields_SAM_FLAG
                | hts_sys::sam_fields_SAM_RNAME
                | hts_sys::sam_fields_SAM_POS
                | hts_sys::sam_fields_SAM_MAPQ
                | hts_sys::sam_fields_SAM_CIGAR,
        )
        .expect("Failed setting cram options");
    }
    let header = bam.header().clone();
    let find = |names: &[&str]| -> Option<(u32, u64)> {
        names.iter().find_map(|n| {
            let tid = header.tid(n.as_bytes())?;
            Some((tid, header.target_len(tid)?))
        })
    };
    let name = |tid: u32| String::from_utf8_lossy(header.tid2name(tid)).into_owned();

    let Some(x) = find(&["chrX", "X"]) else {
        error_exit("--haploid infer: no chrX or X in the alignment header");
    };
    let y = find(&["chrY", "Y"]);
    let autosomes: Vec<(u32, u64)> = (1..=22)
        .filter_map(|i| find(&[&format!("chr{i}"), &i.to_string()]))
        .collect();
    if autosomes.is_empty() {
        error_exit("--haploid infer: no autosomes (chr1-chr22 or 1-22) in the alignment header");
    }

    // Windows: 30 along chrX and chrY each, two per autosome. On chrY only the first half is
    // sampled, as the long arm is mostly heterochromatin (an assembly gap in GRCh38).
    let mut auto_depths = Vec::new();
    for &(tid, len) in &autosomes {
        for frac in [0.3, 0.7] {
            auto_depths.push(window_depth(&mut bam, tid, (len as f64 * frac) as u64));
        }
    }
    let x_depths: Vec<f64> = spread(x.1, 0.05, 0.95, 30)
        .map(|s| window_depth(&mut bam, x.0, s))
        .collect();

    // assembly gaps and unmappable stretches are empty whatever the sex, so leave them out
    let autosomal = median_nonzero(&auto_depths);
    if autosomal < MIN_AUTOSOMAL_DEPTH {
        error_exit(&format!(
            "--haploid infer: autosomal depth ({autosomal:.1}x over sampled windows) is too low \
             to infer which sex chromosomes are haploid; list them with --haploid instead"
        ));
    }
    let x_ratio = median_nonzero(&x_depths) / autosomal;

    let y_covered = y.map(|(tid, len)| {
        let depths: Vec<f64> = spread(len, 0.05, 0.45, 30)
            .map(|s| window_depth(&mut bam, tid, s))
            .collect();
        let covered = depths
            .iter()
            .filter(|&&d| d > Y_WINDOW_COVERED * autosomal)
            .count();
        covered as f64 / depths.len() as f64
    });

    let verdict = decide(x_ratio, y_covered);
    info!(
        "--haploid infer: autosomal depth {autosomal:.1}x, {} at {x_ratio:.2}x of that ({}), {}",
        name(x.0),
        if verdict.x_haploid {
            "one copy"
        } else {
            "two copies"
        },
        match y_covered {
            Some(f) => format!(
                "{} covered in {:.0}% of windows ({})",
                name(y.unwrap().0),
                f * 100.0,
                if verdict.y_present {
                    "present"
                } else {
                    "absent"
                }
            ),
            None => "no chrY in the header".to_string(),
        }
    );
    if x_ratio > X_AMBIGUOUS.0 && x_ratio < X_AMBIGUOUS.1 {
        warn!(
            "--haploid infer: chrX depth is {x_ratio:.2}x the autosomal depth, between the \
             expected 0.5 (one copy) and 1.0 (two copies), which can mean mosaicism, \
             contamination or uneven coverage. chrX is treated as {}; set --haploid explicitly \
             to override",
            if verdict.x_haploid {
                "haploid"
            } else {
                "diploid"
            }
        );
    }

    let mut haploid = Vec::new();
    if verdict.x_haploid {
        haploid.push(name(x.0));
    }
    if let (true, Some((tid, _))) = (verdict.y_present, y) {
        haploid.push(name(tid));
    }
    info!(
        "--haploid infer: treating {} as haploid",
        if haploid.is_empty() {
            "no chromosome".to_string()
        } else {
            haploid.join(",")
        }
    );
    (!haploid.is_empty()).then(|| haploid.join(","))
}

/// `n` window starts evenly spread between fractions `from` and `to` of a chromosome.
fn spread(len: u64, from: f64, to: f64, n: usize) -> impl Iterator<Item = u64> {
    (0..n).map(move |i| (len as f64 * (from + (to - from) * i as f64 / (n - 1) as f64)) as u64)
}

/// Mean depth of primary and supplementary alignments with MAPQ >= 20 over one window.
fn window_depth(bam: &mut bam::IndexedReader, tid: u32, start: u64) -> f64 {
    let end = start + WINDOW;
    bam.fetch((tid, start, end))
        .unwrap_or_else(|e| error_exit(&format!("--haploid infer: fetch failed: {e}")));
    let mut bases = 0u64;
    let mut record = bam::Record::new();
    while let Some(r) = bam.read(&mut record) {
        r.unwrap_or_else(|e| {
            error_exit(&format!("--haploid infer: error reading alignments: {e}"))
        });
        if record.is_unmapped()
            || record.is_secondary()
            || record.is_duplicate()
            || record.is_quality_check_failed()
            || record.mapq() < MIN_MAPQ
        {
            continue;
        }
        let s = (record.reference_start() as u64).max(start);
        let e = (record.reference_end() as u64).min(end);
        bases += e.saturating_sub(s);
    }
    bases as f64 / WINDOW as f64
}

fn median_nonzero(values: &[f64]) -> f64 {
    let mut v: Vec<f64> = values.iter().copied().filter(|&d| d > 0.0).collect();
    if v.is_empty() {
        return 0.0;
    }
    v.sort_by(|a, b| a.total_cmp(b));
    let m = v.len() / 2;
    if v.len().is_multiple_of(2) {
        (v[m - 1] + v[m]) / 2.0
    } else {
        v[m]
    }
}

fn error_exit(msg: &str) -> ! {
    log::error!("{msg}");
    std::process::exit(1);
}

#[test]
fn test_decide() {
    let xy = decide(0.5, Some(0.6));
    assert_eq!(xy, SexChromosomes { x_haploid: true, y_present: true });
    let xx = decide(1.0, Some(0.0));
    assert_eq!(xx, SexChromosomes { x_haploid: false, y_present: false });
    // X0 and XXY
    assert_eq!(decide(0.5, Some(0.0)), SexChromosomes { x_haploid: true, y_present: false });
    assert_eq!(decide(1.0, Some(0.5)), SexChromosomes { x_haploid: false, y_present: true });
    // no chrY in the reference
    assert!(!decide(0.5, None).y_present);
}

#[test]
fn test_median_nonzero() {
    assert_eq!(median_nonzero(&[0.0, 3.0, 1.0, 2.0]), 2.0);
    assert_eq!(median_nonzero(&[0.0, 4.0, 1.0, 2.0, 3.0]), 2.5);
    assert_eq!(median_nonzero(&[0.0]), 0.0);
}

#[test]
fn test_spread_stays_off_the_ends() {
    let starts: Vec<u64> = spread(156_000_000, 0.05, 0.95, 30).collect();
    assert_eq!(starts.len(), 30);
    assert_eq!(starts[0], 7_800_000);
    assert!(*starts.last().unwrap() + WINDOW < 156_000_000 - 400_000);
}
