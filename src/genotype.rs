use crate::{Cli, parse_bam};
use log::debug;
use minimap2::*;
use regex::Regex;
use rust_htslib::bam;
use rust_htslib::bam::Read; // For .records() iterator
use rust_htslib::bam::ext::BamRecordExtensions; // For .reference_end()
use std::sync::OnceLock;

// Compile regex once and reuse across all CS tag parsing
static CS_REGEX: OnceLock<Regex> = OnceLock::new();

/// A read counts towards EXPANSION_OUTLIER when it is at least this many times
/// longer than the longer called allele. These capture large expansions that fell
/// to noise/outliers or were removed as length outliers, and so were missed by both
/// alleles. Hardcoded for now (default 2 reads, 2x longer); can be promoted to CLI
/// arguments later if cohort experience warrants tuning.
const EXPANSION_OUTLIER_MIN_READS: usize = 2;
const EXPANSION_OUTLIER_RATIO: f64 = 2.0;

/// In `--phasing both` QC mode, the reported (Ward) longer-allele length and the
/// DBSCAN longer-allele length are flagged DISCORDANT_LENGTH when their ratio
/// exceeds this. Hardcoded at 2x and deliberately fires liberally: we prioritise
/// sensitivity, so over-flagging for review is acceptable.
const DISCORDANT_LENGTH_RATIO: f64 = 2.0;

/// The reads behind the EXPANSION_OUTLIER flag: the insertions more than
/// [`EXPANSION_OUTLIER_RATIO`] times the longer called allele (the longest consensus),
/// if there are at least [`EXPANSION_OUTLIER_MIN_READS`] of them, and none otherwise.
///
/// The insertions are every read at the locus that reports an allele: all of them when the
/// reads are clustered or haploid, and in a phased run both haplotypes plus the untagged
/// reads that could be long enough (see `parse_bam::Reads::untagged_long`).
fn expansion_outliers<'a>(
    insertions: impl IntoIterator<Item = &'a String>,
    consenses: &[crate::consensus::Consensus],
) -> Vec<String> {
    let longer_allele = longer_allele_len(consenses);
    if longer_allele == 0 {
        return vec![];
    }
    let threshold = EXPANSION_OUTLIER_RATIO * longer_allele as f64;
    let big: Vec<String> = insertions
        .into_iter()
        .filter(|s| s.len() as f64 > threshold)
        .cloned()
        .collect();
    if big.len() >= EXPANSION_OUTLIER_MIN_READS {
        big
    } else {
        vec![]
    }
}

/// Raise EXPANSION_OUTLIER when [`expansion_outliers`] finds reads, and return those reads
/// for the OUTLIERS INFO field.
fn report_expansion_outliers<'a>(
    insertions: impl IntoIterator<Item = &'a String>,
    consenses: &[crate::consensus::Consensus],
    flags: &mut Vec<String>,
) -> Option<Vec<String>> {
    let reads = expansion_outliers(insertions, consenses);
    if reads.is_empty() {
        return None;
    }
    flags.push("EXPANSION_OUTLIER".to_string());
    Some(reads)
}

/// The untagged share of a locus's reads counts as excessive at this many times the sample's
/// baseline (see [`crate::untagged`]) ...
const UNTAGGED_EXCESS_RATIO: f64 = 2.0;
/// ... and at least this much above it, so a well-phased sample (baseline 5%) does not trigger
/// on a few untagged reads at a low-coverage locus.
const UNTAGGED_EXCESS_MIN: f64 = 0.15;

/// Whether a phased call should give way to clustering all reads: the locus has far more
/// untagged reads than the sample does on average ([`untagged_excess`]), and at least
/// `support` of them point to an allele longer than both called ones, by a clip past them or
/// by an extracted allele more than [`EXPANSION_OUTLIER_RATIO`] times the longer one.
fn untagged_conflict(
    tagged: [usize; 3],
    baseline: f64,
    support: usize,
    untagged_clips: &[u32],
    untagged_insertions: &[String],
    consenses: &[crate::consensus::Consensus],
) -> bool {
    if !untagged_excess(tagged, baseline, support) {
        return false;
    }
    let threshold = EXPANSION_OUTLIER_RATIO * longer_allele_len(consenses) as f64;
    let long = untagged_insertions
        .iter()
        .filter(|s| s.len() as f64 > threshold)
        .count();
    untagged_clips.len() + long >= support
}

/// Whether the untagged reads (`tagged[0]`, which includes reads tagged in another phase set)
/// are both at least `support` and a much larger share of the locus than `baseline`.
fn untagged_excess(tagged: [usize; 3], baseline: f64, support: usize) -> bool {
    let total: usize = tagged.iter().sum();
    if tagged[0] < support || total == 0 {
        return false;
    }
    let share = tagged[0] as f64 / total as f64;
    share >= UNTAGGED_EXCESS_RATIO * baseline && share >= baseline + UNTAGGED_EXCESS_MIN
}

/// Length of the longest called allele's consensus, in bases (0 if none called).
fn longer_allele_len(consenses: &[crate::consensus::Consensus]) -> usize {
    consenses
        .iter()
        .filter_map(|c| c.seq.as_ref().map(|s| s.len()))
        .max()
        .unwrap_or(0)
}

/// QC comparison for `--phasing both`: run DBSCAN alongside the reported Ward call,
/// build its consensus alleles, and compare the longer allele of each method.
/// Returns `(discordant, dbscan_rb)` where `discordant` is true when the longer
/// allele lengths differ by more than [`DISCORDANT_LENGTH_RATIO`], and `dbscan_rb`
/// is the DBSCAN allele lengths relative to the reference (for the DBSCAN_RB INFO field).
fn dbscan_qc_comparison(
    insertions: &[String],
    repeat: &crate::repeats::RepeatInterval,
    args: &Cli,
    ward_consenses: &[crate::consensus::Consensus],
) -> (bool, String) {
    let dbscan = crate::phase_insertions::split_dbscan(
        insertions,
        repeat,
        args.support,
        args.dbscan_eps,
        args.dbscan_length_weight,
    );
    let mut dbscan_consenses: Vec<crate::consensus::Consensus> = vec![];
    match dbscan.hap2 {
        Some(hap2) => {
            dbscan_consenses.push(crate::consensus::consensus(
                &dbscan.hap1,
                args.support,
                args.consensus_reads,
                repeat,
                poa_scoring(args),
            ));
            dbscan_consenses.push(crate::consensus::consensus(
                &hap2,
                args.support,
                args.consensus_reads,
                repeat,
                poa_scoring(args),
            ));
        }
        None => {
            let c = crate::consensus::consensus(
                &dbscan.hap1,
                args.support,
                args.consensus_reads,
                repeat,
                poa_scoring(args),
            );
            dbscan_consenses.push(c.clone());
            dbscan_consenses.push(c);
        }
    }

    // the annotated repeat spans end - start + 1 reference bases (1-based inclusive start,
    // BED end), the same length as the REF sequence in the record
    let ref_len = (repeat.end - repeat.start + 1) as i32;
    let dbscan_rb = dbscan_consenses
        .iter()
        .map(|c| match &c.seq {
            Some(s) => (s.len() as i32 - ref_len).to_string(),
            None => ".".to_string(),
        })
        .collect::<Vec<String>>()
        .join(",");

    // Compare on full consensus lengths (always non-negative), so the 2x ratio is well-defined.
    let discordant =
        length_discordant(longer_allele_len(ward_consenses), longer_allele_len(&dbscan_consenses));
    (discordant, dbscan_rb)
}

/// True when two allele lengths differ by more than [`DISCORDANT_LENGTH_RATIO`].
/// A zero length on one side is discordant whenever the other side is non-zero.
fn length_discordant(a: usize, b: usize) -> bool {
    let (lo, hi) = (a.min(b), a.max(b));
    hi as f64 > DISCORDANT_LENGTH_RATIO * lo as f64
}

/// Result of checking reads for quick reference detection
enum ReadCheckResult {
    /// No reads found - return missing genotype immediately
    NoCoverage,
    /// All checked reads are reference-like - return 0|0 without alignment
    QuickReference,
    /// Reads need full alignment
    NeedsAlignment(Box<parse_bam::Reads>),
    /// The reads could not be fetched or read, e.g. a remote CRAM that failed mid-stream
    Failed(String),
}

/// Check if locus appears to be homozygous reference by examining CIGAR of first N reads
///
/// This function fetches all spanning reads and checks the first N for quick reference detection.
/// Returns enum indicating: NoCoverage (.|.), QuickReference (0|0), or NeedsAlignment(reads).
///
/// # Arguments
/// * `bam` - BAM reader
/// * `repeat` - STR target region
/// * `minlen` - Minimum indel length to consider
/// * `quick_ref_reads` - Number of reads to check for quick detection (0 = disabled)
/// * `unphased` - Whether to collect unphased reads
/// * `max_number_reads` - Maximum reads to collect per haplotype
///
/// # Returns
/// ReadCheckResult enum indicating next action
fn check_quick_reference_and_collect_reads(
    bam: &mut bam::IndexedReader,
    repeat: &crate::repeats::RepeatInterval,
    _minlen: usize,
    quick_ref_reads: usize,
    unphased: bool,
    max_number_reads: isize,
    min_mapq: u8,
) -> ReadCheckResult {
    // If quick check disabled, fetch reads normally
    if quick_ref_reads == 0 {
        return match parse_bam::get_overlapping_reads(
            bam,
            repeat,
            unphased,
            max_number_reads,
            min_mapq,
        ) {
            Ok(Some(reads)) => ReadCheckResult::NeedsAlignment(Box::new(reads)),
            Ok(None) => ReadCheckResult::NoCoverage,
            Err(e) => ReadCheckResult::Failed(e),
        };
    }

    let threshold = 3; // Allow ±3bp for sequencing noise
    let mut checked = 0;
    let mut found_variant = false; // Track if we found any variant read
    let mut all_reads = Vec::new();

    // Resolve chromosome name to tid - panic if invalid (configuration error)
    let tid = bam
        .header()
        .tid(repeat.chrom.as_bytes())
        .unwrap_or_else(|| panic!("Invalid chromosome {}", repeat.chrom));

    // Fetch reads spanning the locus. A failure is an error for this locus, not a no-call:
    // skipping unreadable reads would genotype it from whatever happened to be read.
    if let Err(err) = bam.fetch((tid, repeat.start - 1, repeat.end)) {
        return ReadCheckResult::Failed(format!("Failure to extract reads for {repeat}: {err}"));
    }

    // Collect all spanning reads while checking first N for quick reference
    for r in bam.records() {
        let r = match r {
            Ok(record) => record,
            Err(err) => {
                return ReadCheckResult::Failed(format!("Error reading reads for {repeat}: {err}"));
            }
        };

        // Skip poorly mapped reads or reads that don't fully span
        if r.mapq() < min_mapq
            || r.reference_start() > repeat.start.into()
            || r.reference_end() < repeat.end.into()
        {
            continue;
        }

        // Check first N reads for quick reference detection
        if checked < quick_ref_reads {
            // Add 15bp padding to region boundaries to catch indels near edges
            let padded_start = repeat.start.saturating_sub(15);
            let padded_end = repeat.end + 15;
            let length_diff =
                parse_bam::calculate_all_length_diff_from_cigar(&r, padded_start, padded_end);

            debug!(
                "  Read {}: length_diff={}, threshold={}",
                checked + 1,
                length_diff.abs(),
                threshold
            );

            // If any read shows significant length difference, this is not 0|0
            // Continue collecting all reads for normal genotyping
            if length_diff.abs() > threshold {
                found_variant = true;
                debug!(
                    "  → Variant detected! length_diff={} > threshold={}",
                    length_diff.abs(),
                    threshold
                );
                all_reads.push(r);
                checked = quick_ref_reads; // Stop checking, just collect
                continue;
            }
            checked += 1;
        }

        all_reads.push(r);
    }

    // Early return for no coverage - avoid expensive processing
    if all_reads.is_empty() {
        return ReadCheckResult::NoCoverage;
    }

    // If we checked at least 5 reads and all were reference-like, it's 0|0
    if checked >= 5 && !found_variant {
        // All checked reads were within threshold - this is homozygous reference
        debug!(
            "Quick reference detected at {}:{}-{}, checked {} reads",
            repeat.chrom, repeat.start, repeat.end, checked
        );
        return ReadCheckResult::QuickReference;
    }

    // Not homozygous reference - process collected reads for genotyping
    match parse_bam::process_collected_reads(all_reads, repeat, unphased, max_number_reads) {
        Some(reads) => ReadCheckResult::NeedsAlignment(Box::new(reads)),
        None => ReadCheckResult::NoCoverage,
    }
}

// when running multithreaded, the indexedreader has to be created every time again
// this is probably expensive

/// How much longer than the called allele a clip must be to count as evidence of a second,
/// longer allele with `--unphased` (#34). A read that does not span an allele of length A
/// clips at most about A bases of it, so counting every clip turned 97 correct 1/1 calls at
/// HG002 long expansions into 1/. half-calls. With this margin 16 calls change, 13 of which had
/// missed a second allele (e.g. 1934/1934 where the truth is 1934/22234).
const UNSPANNED_MARGIN: u32 = 200;

/// The `clips` that point to an allele longer than any of `called`: all of them when any
/// of the alleles is unresolved (its length is unknown, so no clip can be ruled out), otherwise
/// those more than [`UNSPANNED_MARGIN`] longer than the longest. A shorter clip is a read that
/// did not span an allele already measured.
fn unspanned_clips(clips: &[u32], called: &[&crate::consensus::Consensus]) -> Vec<u32> {
    let longest = if called.iter().any(|c| c.seq.is_none()) {
        None
    } else {
        called
            .iter()
            .filter_map(|c| c.seq.as_ref())
            .map(String::len)
            .max()
    };
    match longest {
        None => clips.to_vec(),
        Some(len) => clips
            .iter()
            .copied()
            .filter(|&clip| clip > len as u32 + UNSPANNED_MARGIN)
            .collect(),
    }
}

/// `UNSPANNED_EXPANSION=<n>;UNSPANNED_LEN=<median>,<max>` for `clips` pointing to an allele the
/// call does not contain, once there are at least `support` of them. A clip is a lower bound on
/// the length of the allele its read did not span (the split-read estimate is close to the
/// allele itself), so the median is a conservative size and the maximum the tightest bound,
/// though also the one a stray clip can inflate. The lower middle value is taken as the median.
fn unspanned_info(clips: &[u32], support: usize) -> Option<String> {
    if clips.is_empty() || clips.len() < support {
        return None;
    }
    let mut sorted = clips.to_vec();
    sorted.sort_unstable();
    let median = sorted[(sorted.len() - 1) / 2];
    let max = sorted[sorted.len() - 1];
    Some(format!("UNSPANNED_EXPANSION={};UNSPANNED_LEN={median},{max}", clips.len()))
}

/// How far apart two consensus lengths may be and still be snapped to one allele.
const SNAP_MAX_DIFF: usize = 2;

/// Report two called alleles as one when only their consensus sets them apart: their
/// consensus lengths differ by at most [`SNAP_MAX_DIFF`] while the median read lengths of the
/// two read groups are equal. In ONT homopolymers and short repeats a POA consensus easily
/// runs a base longer or shorter than most of its reads, so two haplotypes with identical read
/// lengths came out 1-2 bp apart (e.g. 16,15 for a 15/15 truth), or both a base off.
///
/// Both alleles then get the consensus whose length is that shared median: one of the two
/// if either has it, else a consensus of both groups' reads together; if none has it, the
/// call is left alone. On HG002 stage B, rescoring with the median read lengths this way
/// made 290 calls exact and 62 wrong (exact 96.61 -> 97.15 phased, 92.70 -> 93.08 unphased).
fn snap_homozygous(
    consenses: &mut [crate::consensus::Consensus],
    reads: [&[String]; 2],
    repeat: &crate::repeats::RepeatInterval,
    args: &Cli,
) {
    if args.no_homozygous_snap {
        return;
    }
    let [first, second] = consenses else {
        return;
    };
    let (Some(seq1), Some(seq2)) = (&first.seq, &second.seq) else {
        return;
    };
    let median = first.median_length;
    if second.median_length != median
        || seq1.len().abs_diff(seq2.len()) > SNAP_MAX_DIFF
        || seq1.len() == median && seq2.len() == median
    {
        return;
    }
    let seq = if seq1.len() == median {
        seq1.clone()
    } else if seq2.len() == median {
        seq2.clone()
    } else {
        let pooled: Vec<String> = reads.concat();
        match crate::consensus::consensus(
            &pooled,
            args.support,
            args.consensus_reads,
            repeat,
            poa_scoring(args),
        )
        .seq
        {
            Some(seq) if seq.len() == median => seq,
            _ => return,
        }
    };
    debug!("{repeat}: one allele of {median} bp, not {} and {}", seq1.len(), seq2.len());
    first.seq = Some(seq.clone());
    second.seq = Some(seq);
}

/// POA scoring as configured on the command line.
///
/// Costs are positive numbers, as poasta takes them.
fn poa_scoring(args: &Cli) -> crate::consensus::PoaScoring {
    crate::consensus::PoaScoring {
        medoid_seed: args.poa_medoid_seed,
        trim_fraction: args.poa_trim_fraction,
        mismatch: args.poa_mismatch,
        gap: args.poa_gap,
        ties: args.poa_ties,
        outlier_std_factor: args.outlier_std_factor,
        outlier_min_std: args.outlier_min_std,
    }
}

pub fn genotype_repeat_multithreaded(
    repeat: &mut crate::repeats::RepeatInterval,
    args: &Cli,
) -> Result<crate::vcf::VCFRecord, String> {
    if args.debug {
        repeat.set_time_stamp()
    }
    let mut bam = parse_bam::create_bam_reader(&args.bam, &args.fasta);
    genotype_repeat(repeat, args, &mut bam)
}

// when running singlethreaded, the indexedreader is created once and simply passed on
pub fn genotype_repeat_singlethreaded(
    repeat: &mut crate::repeats::RepeatInterval,
    args: &Cli,
    bam: &mut bam::IndexedReader,
) -> Result<crate::vcf::VCFRecord, String> {
    if args.debug {
        repeat.set_time_stamp()
    }
    genotype_repeat(repeat, args, bam)
}

/// Genotype a repeat with pre-extracted reads (for batch processing)
///
/// This function is used when reads have already been fetched and filtered
/// as part of batch processing. It skips the BAM fetch and read extraction
/// steps and goes straight to alignment and genotyping.
pub fn genotype_with_extracted_reads(
    repeat: &mut crate::repeats::RepeatInterval,
    reads: parse_bam::Reads,
    args: &Cli,
) -> Result<crate::vcf::VCFRecord, String> {
    if args.debug {
        repeat.set_time_stamp()
    }

    let flanking = 5000;
    let mut flags: Vec<String> = vec![];
    // #34: reads ending in a large clip at the repeat belong to an allele they do not span.
    // UNSPANNED_EXPANSION is only raised where that changes what the call says: a no-call, an
    // allele left unresolved, or clips longer than the allele called for their reads (see
    // unspanned_clips). Clips next to an allele that spanning reads already measured add
    // nothing, as at most expansions short enough for some reads to span.
    let clipped_all: Vec<u32> = reads.clipped.concat();
    // clips pointing past the called alleles, set by the path that makes the call
    let mut unspanned: Vec<u32> = vec![];

    // Open FASTA reader to get reference sequence
    let fasta_reader = rust_htslib::faidx::Reader::from_path(&args.fasta)
        .unwrap_or_else(|_| panic!("Failed to open FASTA file: {}", args.fasta));

    let repeat_ref_seq = match repeat.reference_repeat_sequence_with_reader(&fasta_reader) {
        Some(seq) => seq,
        None => {
            return Ok(crate::vcf::VCFRecord::missing_genotype(repeat, "N", ".".to_string(), args));
        }
    };

    // a no-call keeps the clip evidence, which is all there is to report at such a locus
    let missing = |support: String, flags: &[String]| {
        let mut record =
            crate::vcf::VCFRecord::missing_genotype(repeat, &repeat_ref_seq, support, args);
        let mut flags = flags.to_vec();
        if let Some(flag) = unspanned_info(&clipped_all, args.support) {
            flags.insert(0, flag);
        }
        if !flags.is_empty() {
            record.flags = format!("{};", flags.join(";"));
        }
        record
    };

    // In --fast mode the reads were already cut down to the repeat allele straight from
    // the BAM alignment, so no artificial reference and no re-alignment are needed.
    let aligner = if reads.sliced {
        None
    } else {
        let repeat_compressed_reference =
            repeat.make_repeat_compressed_sequence_with_reader(&fasta_reader, flanking);
        Some(
            minimap2::Aligner::builder()
                .map_ont()
                .with_index_threads(1)
                .with_cigar()
                .with_seq(&repeat_compressed_reference)
                .unwrap_or_else(|err| panic!("Unable to build index:\n{err}")),
        )
    };

    // Set up vectors to collect the results
    let mut consenses: Vec<crate::consensus::Consensus> = vec![];
    let mut all_insertions = if args.somatic { Some(vec![]) } else { None };
    // reads behind EXPANSION_OUTLIER, reported in the OUTLIERS INFO field
    let mut outliers: Option<Vec<String>> = None;
    // number of clusters found by the DBSCAN phasing strategy (None for Ward / phased input)
    let mut n_clusters: Option<usize> = None;
    // DBSCAN allele lengths for the DBSCAN_RB INFO field, only set in `--phasing both` QC mode
    // when the DBSCAN call is substantially length-discordant with the reported Ward call.
    let mut dbscan_rb: Option<String> = None;

    // alignments can be extracted in an unphased manner, if the chromosome is --haploid or the --unphased is set
    let unphased = crate::vcf::chrom_is_haploid(args, &repeat.chrom) || args.is_unphased();
    // phase set of the call, cleared when a phased run falls back to clustering
    let mut ps = reads.ps;

    if crate::vcf::chrom_is_haploid(args, &repeat.chrom) {
        // Haploid chromosome
        let seq = &reads.phase0;
        debug!("{repeat}: Haploid: Aligning {} reads", seq.len());
        let insertions = get_insertions(seq, aligner.as_ref(), args, flanking, repeat);
        debug!("{repeat}: Haploid: Creating consensus from {} insertions", insertions.len());
        if insertions.len() < args.support {
            return Ok(missing(insertions.len().to_string(), &flags));
        }
        // A haploid chromosome yields a single consensus / haplotype, pushed once;
        // vcf.rs reports it as a single allele value per the VCF specification.
        let consensus = crate::consensus::consensus(
            &insertions,
            args.support,
            args.consensus_reads,
            repeat,
            poa_scoring(args),
        );
        unspanned = unspanned_clips(&clipped_all, &[&consensus]);
        consenses.push(consensus);
        outliers = report_expansion_outliers(&insertions, &consenses, &mut flags);
        if let Some(ref mut all_ins) = all_insertions {
            all_ins.push(insertions.join(":"));
        }
    } else {
        // Reads to split into two alleles by clustering, with the clips that go with them:
        // every read with --unphased, and in a phased run every read at a locus whose HP tags
        // cannot support a call per haplotype
        let pooled: Option<(Vec<String>, Vec<u32>)> = if unphased {
            let seq = &reads.phase0;
            debug!("{repeat}: Unphased: Aligning {} reads", seq.len());
            Some((
                get_insertions(seq, aligner.as_ref(), args, flanking, repeat),
                reads.clipped[0].clone(),
            ))
        } else {
            let seq1 = &reads.phase1;
            let seq2 = &reads.phase2;
            debug!(
                "{repeat}: Phased: Aligning {} and {} reads for haplotypes 1 and 2",
                seq1.len(),
                seq2.len()
            );
            let insertions1 = get_insertions(seq1, aligner.as_ref(), args, flanking, repeat);
            let insertions2 = get_insertions(seq2, aligner.as_ref(), args, flanking, repeat);
            debug!(
                "{repeat}: Phased: Got {} and {} insertions for haplotypes 1 and 2",
                insertions1.len(),
                insertions2.len()
            );
            let short = [
                insertions1.len() < args.support,
                insertions2.len() < args.support,
            ];
            // #34: one haplotype lacks spanning reads but its reads end clipped at the repeat,
            // i.e. it carries an allele too long for them. The other haplotype is still called,
            // as a half-call (e.g. 0|.), rather than discarding it along with the unresolved one.
            let half_call = short[0] != short[1]
                && reads.clipped[if short[0] { 1 } else { 2 }].len() >= args.support;
            if !short[0] && !short[1] || half_call {
                for (insertions, unresolved) in [(&insertions1, short[0]), (&insertions2, short[1])]
                {
                    consenses.push(if unresolved {
                        crate::consensus::Consensus {
                            support: insertions.len(),
                            ..Default::default()
                        }
                    } else {
                        crate::consensus::consensus(
                            insertions,
                            args.support,
                            args.consensus_reads,
                            repeat,
                            poa_scoring(args),
                        )
                    });
                }
                snap_homozygous(&mut consenses, [&insertions1, &insertions2], repeat, args);
                // untagged reads count towards EXPANSION_OUTLIER too: a long allele can lose
                // its HP tags. Only the few that looked long from their CIGAR are extracted.
                let untagged = if reads.untagged_long.is_empty() {
                    vec![]
                } else {
                    debug!(
                        "{repeat}: extracting {} of {} untagged reads for EXPANSION_OUTLIER",
                        reads.untagged_long.len(),
                        reads.phase0.len()
                    );
                    get_insertions(&reads.untagged_long, aligner.as_ref(), args, flanking, repeat)
                };
                // untagged clips against the longer allele
                let untagged_clips =
                    unspanned_clips(&reads.clipped[0], &[&consenses[0], &consenses[1]]);
                if !half_call
                    && untagged_conflict(
                        reads.tagged,
                        args.untagged_baseline,
                        args.support,
                        &untagged_clips,
                        &untagged,
                        &consenses,
                    )
                {
                    // Far more reads than usual lost their HP tags here, and they point to an
                    // allele longer than both called ones: the hallmark of an expansion whose
                    // reads were clipped too short to be phased. The tags cannot be trusted to
                    // separate the alleles, so all reads are pooled and split by clustering.
                    consenses.clear();
                    let insertions0 =
                        get_insertions(&reads.phase0, aligner.as_ref(), args, flanking, repeat);
                    debug!(
                        "{repeat}: Phased: {} of {} reads untagged with clips past the alleles, \
                         pooling",
                        reads.tagged[0],
                        reads.tagged.iter().sum::<usize>()
                    );
                    let mut insertions = [insertions1, insertions2, insertions0].concat();
                    if args.max_number_reads != -1 {
                        parse_bam::downsample_reads_inplace(
                            &mut insertions,
                            args.max_number_reads as usize,
                        );
                    }
                    flags.push("UNTAGGED_FALLBACK".to_string());
                    ps = None;
                    Some((insertions, reads.clipped.concat()))
                } else {
                    outliers = report_expansion_outliers(
                        insertions1.iter().chain(&insertions2).chain(&untagged),
                        &consenses,
                        &mut flags,
                    );
                    // each haplotype's clips against its own allele (all of them for an
                    // unresolved one)
                    unspanned = [
                        unspanned_clips(&reads.clipped[1], &[&consenses[0]]),
                        unspanned_clips(&reads.clipped[2], &[&consenses[1]]),
                        untagged_clips,
                    ]
                    .concat();
                    if let Some(ref mut all_ins) = all_insertions {
                        all_ins.push(insertions1.join(":"));
                        all_ins.push(insertions2.join(":"));
                    }
                    None
                }
            } else if reads.tagged[1] >= args.support && reads.tagged[2] >= args.support {
                // Both haplotypes have enough tagged reads, but too few of one span the repeat,
                // typically an allele too long for its reads (with too few clipped reads for a
                // half-call). Pooling would let the other haplotype's reads outvote it into a
                // confident homozygous call, so this stays a no-call.
                return Ok(missing(format!("{},{}", insertions1.len(), insertions2.len()), &flags));
            } else {
                // A haplotype has fewer than --support tagged reads: the locus is in a run of
                // homozygosity or a gap between phase blocks, where the phaser had no
                // heterozygous variants to tag reads with, or most of its tagged reads came from
                // another phase set than the main one and count as untagged (see
                // call::collect_reads). The untagged reads would otherwise go unused while the
                // locus is a no-call, so all reads are pooled and split by clustering, as with
                // --unphased.
                let (n1, n2) = (insertions1.len(), insertions2.len());
                let insertions0 =
                    get_insertions(&reads.phase0, aligner.as_ref(), args, flanking, repeat);
                let mut insertions = [insertions1, insertions2, insertions0].concat();
                if insertions.len() < args.support {
                    return Ok(missing(format!("{n1},{n2}"), &flags));
                }
                debug!(
                    "{repeat}: Phased: too few tagged reads ({n1},{n2}), pooling {} reads",
                    insertions.len()
                );
                if args.max_number_reads != -1 {
                    parse_bam::downsample_reads_inplace(
                        &mut insertions,
                        args.max_number_reads as usize,
                    );
                }
                flags.push("UNPHASED_FALLBACK".to_string());
                // the alleles come from clustering, so they have no phase
                ps = None;
                Some((insertions, reads.clipped.concat()))
            }
        };

        if let Some((insertions, clipped)) = pooled {
            if insertions.len() < args.support {
                debug!("{repeat}: Not enough insertions found: {}", insertions.len());
                return Ok(missing(insertions.len().to_string(), &flags));
            }
            if insertions.len() == 1 {
                // only the first allele is filled, so the second is unresolved and every clip
                // counts (possible only with --support 1)
                if let Some(flag) = unspanned_info(&clipped, args.support) {
                    flags.insert(0, flag);
                }
                return Ok(crate::vcf::VCFRecord::single_read(
                    &insertions[0],
                    repeat,
                    &repeat_ref_seq,
                    all_insertions,
                    ps,
                    flags,
                    args,
                ));
            }

            debug!("{repeat}: Phasing {} insertions", insertions.len());
            let phased = match args.phasing_strategy() {
                crate::PhasingStrategy::Ward => crate::phase_insertions::split(
                    &insertions,
                    repeat,
                    args.min_haplotype_fraction,
                    args.support,
                ),
                crate::PhasingStrategy::Dbscan => crate::phase_insertions::split_dbscan(
                    &insertions,
                    repeat,
                    args.support,
                    args.dbscan_eps,
                    args.dbscan_length_weight,
                ),
                // 'both' reports the Ward call; DBSCAN is run separately below for QC discordance.
                crate::PhasingStrategy::Both => crate::phase_insertions::split(
                    &insertions,
                    repeat,
                    args.min_haplotype_fraction,
                    args.support,
                ),
            };
            match phased.hap2 {
                Some(phase2) => {
                    consenses.push(crate::consensus::consensus(
                        &phased.hap1,
                        args.support,
                        args.consensus_reads,
                        repeat,
                        poa_scoring(args),
                    ));
                    consenses.push(crate::consensus::consensus(
                        &phase2,
                        args.support,
                        args.consensus_reads,
                        repeat,
                        poa_scoring(args),
                    ));
                    snap_homozygous(&mut consenses, [&phased.hap1, &phase2], repeat, args);
                    unspanned = unspanned_clips(&clipped, &[&consenses[0], &consenses[1]]);
                    if let Some(ref mut all_ins) = all_insertions {
                        all_ins.push(phased.hap1.join(":"));
                        all_ins.push(phase2.join(":"));
                    }
                }
                None => {
                    if phased.hap1.len() < args.support {
                        return Ok(missing(insertions.len().to_string(), &flags));
                    }
                    let consensus = crate::consensus::consensus(
                        &phased.hap1,
                        args.support,
                        args.consensus_reads,
                        repeat,
                        poa_scoring(args),
                    );
                    // #34: every spanning read fell in one cluster, but reads whose clips are longer
                    // than that cluster's allele point to a second, longer allele they could not
                    // span. Clips shorter than it are just reads not spanning the same allele, as at
                    // a homozygous expansion, and leave the call alone.
                    unspanned = unspanned_clips(&clipped, &[&consensus]);
                    let longer = unspanned.len();
                    if longer >= args.support {
                        // reporting the cluster twice would be a confident homozygous call that
                        // misses the longer allele, so it is left unresolved (e.g. 0/.) instead
                        consenses.push(consensus);
                        consenses.push(crate::consensus::Consensus {
                            support: longer,
                            ..Default::default()
                        });
                    } else {
                        consenses.push(consensus.clone());
                        consenses.push(consensus);
                    }
                    // only a genuine clustering failure is flagged; a single cluster is a
                    // legitimate homozygous call and carries no flag
                    if let Some(splitflag) = phased.flag {
                        flags.push(splitflag);
                    }
                    if let Some(ref mut all_ins) = all_insertions {
                        all_ins.push(phased.hap1.join(":"));
                    }
                }
            }
            n_clusters = phased.n_clusters;
            outliers = report_expansion_outliers(&insertions, &consenses, &mut flags);
            if matches!(args.phasing_strategy(), crate::PhasingStrategy::Both) {
                let (discordant, dbscan_rb_str) =
                    dbscan_qc_comparison(&insertions, repeat, args, &consenses);
                if discordant {
                    flags.push("DISCORDANT_LENGTH".to_string());
                    dbscan_rb = Some(dbscan_rb_str);
                }
            }
        }
    }

    if let Some(flag) = unspanned_info(&unspanned, args.support) {
        flags.insert(0, flag);
    }
    if args.debug {
        debug!("{repeat}: Creating VCF record");
    }
    Ok(crate::vcf::VCFRecord::new(
        consenses,
        repeat_ref_seq,
        all_insertions,
        outliers,
        n_clusters,
        dbscan_rb,
        repeat,
        ps,
        flags,
        args,
    ))
}

/// This function genotypes a particular repeat defined by chrom, start and end in the specified bam file
/// With --mode sensitive, insertions of at least minlen at the junction are considered
/// The bam file is expected to be phased using the HP tag, unless --unphased is specified
/// haploid (sex) chromosomes should be listed under --haploid
fn genotype_repeat(
    repeat: &crate::repeats::RepeatInterval,
    args: &Cli,
    bam: &mut bam::IndexedReader,
) -> Result<crate::vcf::VCFRecord, String> {
    let flanking = 5000;
    let mut flags: Vec<String> = vec![];

    // alignments can be extracted in an unphased manner, if the chromosome is --haploid or the --unphased is set
    // this means that --haploid overrides the phases which could be present in the bam file
    let unphased = crate::vcf::chrom_is_haploid(args, &repeat.chrom) || args.is_unphased();

    // Check for quick reference (0|0), no coverage (.|.), or needs alignment
    // If alignment_all is set, disable quick reference check (set to 0)
    // Otherwise check first 25 reads for quick reference detection
    let quick_ref_reads = if args.alignment_all { 0 } else { 25 };

    let read_check = check_quick_reference_and_collect_reads(
        bam,
        repeat,
        args.minlen,
        quick_ref_reads,
        unphased,
        args.max_number_reads,
        args.mapq,
    );

    if let ReadCheckResult::Failed(e) = read_check {
        return Err(e);
    }

    // Handle no coverage case early - skip all expensive operations
    if let ReadCheckResult::NoCoverage = read_check {
        // Open FASTA reader to get reference sequence for missing genotype
        let fasta_reader = rust_htslib::faidx::Reader::from_path(&args.fasta)
            .unwrap_or_else(|_| panic!("Failed to open FASTA file: {}", args.fasta));

        let repeat_ref_seq = match repeat.reference_repeat_sequence_with_reader(&fasta_reader) {
            Some(seq) => seq,
            None => {
                return Ok(crate::vcf::VCFRecord::missing_genotype(
                    repeat,
                    "N",
                    ".".to_string(),
                    args,
                ));
            }
        };

        return Ok(crate::vcf::VCFRecord::missing_genotype(
            repeat,
            &repeat_ref_seq,
            0.to_string(),
            args,
        ));
    }

    // Open FASTA reader once and reuse for both reference extraction and compressed sequence
    let fasta_reader = rust_htslib::faidx::Reader::from_path(&args.fasta)
        .unwrap_or_else(|_| panic!("Failed to open FASTA file: {}", args.fasta));

    let repeat_ref_seq = match repeat.reference_repeat_sequence_with_reader(&fasta_reader) {
        Some(seq) => seq,
        // Return a missing genotype if the repeat is not found in the fasta file
        None => {
            return Ok(crate::vcf::VCFRecord::missing_genotype(repeat, "N", ".".to_string(), args));
        }
    };

    // Handle quick reference case - return 0|0 without alignment
    if let ReadCheckResult::QuickReference = read_check {
        debug!("Fast reference check: {repeat} appears to be 0|0, skipping alignment");
        flags.push("QUICKREF".to_string());
        return Ok(crate::vcf::VCFRecord::quick_reference(repeat, &repeat_ref_seq, flags, args));
    }

    // Extract reads from the enum
    let reads = match read_check {
        ReadCheckResult::NeedsAlignment(reads) => *reads,
        _ => unreachable!("Already handled NoCoverage and QuickReference"),
    };

    let repeat_compressed_reference =
        repeat.make_repeat_compressed_sequence_with_reader(&fasta_reader, flanking);

    // Create an index for minimap2 alignment to the artificial reference
    let aligner = minimap2::Aligner::builder()
        .map_ont()
        .with_index_threads(1)
        .with_cigar()
        .with_seq(&repeat_compressed_reference)
        .unwrap_or_else(|err| panic!("Unable to build index:\n{err}"));

    // Set up vectors to collect the results
    let mut consenses: Vec<crate::consensus::Consensus> = vec![];
    // only used with --somatic: collecting all individual insertions
    let mut all_insertions = if args.somatic { Some(vec![]) } else { None };
    // reads behind EXPANSION_OUTLIER, reported in the OUTLIERS INFO field
    let mut outliers: Option<Vec<String>> = None;
    // number of clusters found by the DBSCAN phasing strategy (None for Ward / phased input)
    let mut n_clusters: Option<usize> = None;
    // DBSCAN allele lengths for the DBSCAN_RB INFO field, only set in `--phasing both` QC mode
    // when the DBSCAN call is substantially length-discordant with the reported Ward call.
    let mut dbscan_rb: Option<String> = None;

    // The rest of the function has three mutually exclusive options from here.
    // Either the reads are from a haploid chromosome, unphased or phased by a tool like WhatsHap/hiphase/...
    // A chromosome being haploid overrides the other options, including if the alignments were phased by a tool

    if crate::vcf::chrom_is_haploid(args, &repeat.chrom) {
        // if the chromosome is haploid, all reads were put in phase 0
        let seq = &reads.phase0;
        debug!("{repeat}: Haploid: Aligning {} reads", seq.len());
        let insertions =
            find_insertions(seq, &aligner, args.minlen, flanking, args.junction_window, repeat);
        debug!("{repeat}: Haploid: Creating consensus from {} insertions", insertions.len(),);
        if insertions.len() < args.support {
            // Return a missing genotype if not enough insertions are found
            return Ok(crate::vcf::VCFRecord::missing_genotype(
                repeat,
                &repeat_ref_seq,
                insertions.len().to_string(),
                args,
            ));
        }
        // There is only one haplotype on a haploid chromosome: a single consensus is pushed and
        // vcf.rs reports it as a single allele value (e.g. "1") per the VCF specification.
        let consensus = crate::consensus::consensus(
            &insertions,
            args.support,
            args.consensus_reads,
            repeat,
            poa_scoring(args),
        );
        consenses.push(consensus);
        outliers = report_expansion_outliers(&insertions, &consenses, &mut flags);
        if let Some(ref mut all_ins) = all_insertions {
            // store all inserted sequences for identifying somatic variation
            all_ins.push(insertions.join(":"));
        }
    } else if args.is_unphased() {
        // get the sequences
        let seq = &reads.phase0;
        debug!("{repeat}: Unphased: Aligning {} reads", seq.len());
        // align the reads to the new repeat-compressed reference
        let insertions =
            find_insertions(seq, &aligner, args.minlen, flanking, args.junction_window, repeat);
        if insertions.len() < args.support {
            // Return a missing genotype if not enough insertions are found
            // this is too lenient - the support parameter is meant to be per haplotype
            debug!("{repeat}: Not enough insertions found: {}", insertions.len());
            return Ok(crate::vcf::VCFRecord::missing_genotype(
                repeat,
                &repeat_ref_seq,
                insertions.len().to_string(),
                args,
            ));
        }
        // handle the special case where there is only 1 read for the repeat (but minimal support is 1 so it passes)
        // no need to make a consensus or phase, just report the single read
        if insertions.len() == 1 {
            return Ok(crate::vcf::VCFRecord::single_read(
                &insertions[0],
                repeat,
                &repeat_ref_seq,
                all_insertions,
                reads.ps,
                flags,
                args,
            ));
        }

        debug!("{repeat}: Phasing {} insertions", insertions.len(),);
        let phased = match args.phasing_strategy() {
            crate::PhasingStrategy::Ward => crate::phase_insertions::split(
                &insertions,
                repeat,
                args.min_haplotype_fraction,
                args.support,
            ),
            crate::PhasingStrategy::Dbscan => crate::phase_insertions::split_dbscan(
                &insertions,
                repeat,
                args.support,
                args.dbscan_eps,
                args.dbscan_length_weight,
            ),
            // 'both' reports the Ward call; DBSCAN is run separately below for QC discordance.
            crate::PhasingStrategy::Both => crate::phase_insertions::split(
                &insertions,
                repeat,
                args.min_haplotype_fraction,
                args.support,
            ),
        };
        match phased.hap2 {
            Some(phase2) => {
                consenses.push(crate::consensus::consensus(
                    &phased.hap1,
                    args.support,
                    args.consensus_reads,
                    repeat,
                    poa_scoring(args),
                ));
                consenses.push(crate::consensus::consensus(
                    &phase2,
                    args.support,
                    args.consensus_reads,
                    repeat,
                    poa_scoring(args),
                ));
                // store all inserted sequences for identifying somatic variation
                if let Some(ref mut all_ins) = all_insertions {
                    all_ins.extend([phased.hap1.join(":"), phase2.join(":")]);
                }
            }
            None => {
                // there was only one haplotype, homozygous, so this gets duplicated for reporting
                // not sure if cloning is the best approach here, but this is only the case for unphased data
                // and therefore is typically for small datasets obtained through capture methods
                let consensus = crate::consensus::consensus(
                    &phased.hap1,
                    args.support,
                    args.consensus_reads,
                    repeat,
                    poa_scoring(args),
                );
                consenses.push(consensus.clone());
                consenses.push(consensus);
                // store all inserted sequences for identifying somatic variation
                if let Some(ref mut all_ins) = all_insertions {
                    all_ins.push(phased.hap1.join(":"));
                }
                // escalate the flag to the VCF
                if let Some(splitflag) = phased.flag {
                    flags.push(splitflag);
                }
            }
        }
        n_clusters = phased.n_clusters;
        outliers = report_expansion_outliers(&insertions, &consenses, &mut flags);
        if matches!(args.phasing_strategy(), crate::PhasingStrategy::Both) {
            let (discordant, dbscan_rb_str) =
                dbscan_qc_comparison(&insertions, repeat, args, &consenses);
            if discordant {
                flags.push("DISCORDANT_LENGTH".to_string());
                dbscan_rb = Some(dbscan_rb_str);
            }
        }
    } else {
        // input alignments are already phased
        for (phase, seq) in [(1, &reads.phase1), (2, &reads.phase2)] {
            // get the sequences of this phase
            debug!("{repeat}: Phase {}: Aligning {} reads", phase, seq.len());
            let insertions =
                find_insertions(seq, &aligner, args.minlen, flanking, args.junction_window, repeat);

            debug!(
                "{repeat}: Phase {}: Creating consensus from {} insertions",
                phase,
                insertions.len(),
            );
            consenses.push(crate::consensus::consensus(
                &insertions,
                args.support,
                args.consensus_reads,
                repeat,
                poa_scoring(args),
            ));

            if let Some(ref mut all_ins) = all_insertions {
                // store all inserted sequences for identifying somatic variation
                all_ins.push(insertions.join(":"));
            }
        }
    }
    Ok(crate::vcf::VCFRecord::new(
        consenses,
        repeat_ref_seq,
        all_insertions,
        outliers,
        n_clusters,
        dbscan_rb,
        repeat,
        reads.ps,
        flags,
        args,
    ))
}

/// Turn the per-read sequences of one haplotype into repeat alleles.
///
/// With an `aligner` (default mode) the reads are whole reads that still have to be
/// aligned to the repeat-compressed reference; without one (`--fast`) they are already
/// the repeat alleles cut out of the BAM alignment and only need converting to `String`.
fn get_insertions(
    seq: &[Vec<u8>],
    aligner: Option<&Aligner<Built>>,
    args: &Cli,
    flanking: u32,
    repeat: &crate::repeats::RepeatInterval,
) -> Vec<String> {
    match aligner {
        Some(aligner) => {
            find_insertions(seq, aligner, args.minlen, flanking, args.junction_window, repeat)
        }
        None => seq
            .iter()
            .filter(|s| !s.is_empty())
            .map(|s| String::from_utf8_lossy(s).into_owned())
            .collect(),
    }
}

// may adapt the function below to allow for multiple alignment methods later
fn find_insertions(
    seq: &[Vec<u8>],
    aligner: &Aligner<Built>,
    minlen: usize,
    flanking: u32,
    junction_window: i32,
    repeat: &crate::repeats::RepeatInterval,
) -> Vec<String> {
    let mut insertions = vec![];

    // align the reads to the new repeat-compressed reference
    for s in seq {
        if s.is_empty() {
            debug!("{repeat}: Skipping empty read sequence");
            continue;
        }
        let mapping = aligner.map(s.as_slice(), true, false, None, None, None).unwrap_or_else(|err| panic!("Unable to align read with seq {s:?} to repeat-compressed reference for {repeat}\n{err}", s=s.to_ascii_uppercase()));
        // A read can align to the artificial reference more than once, which happens a lot
        // in segmental duplications. Only the primary alignment is this read's observation
        // of the allele: taking the others too would count one read several times towards
        // read support and the minimum support threshold, and feed near-duplicate sequences
        // to the clustering and the consensus.
        for read in mapping {
            if !read.is_primary {
                continue;
            }
            if let Some(s) = parse_cs(read, minlen, flanking, junction_window, repeat) {
                // slice out inserted sequences from the CS tag
                insertions.push(s.to_uppercase())
            }
        }
    }
    insertions
}

fn parse_cs(
    read: Mapping,
    minlen: usize,
    flanking: u32,
    junction_window: i32,
    repeat: &crate::repeats::RepeatInterval,
) -> Option<String> {
    // parses the CS tag of a <read> and returns the inserted sequence if it is at least <minlen> long
    // the reads are aligned to the repeat compressed reference genome,
    // which was constructed with <flanking> number of bases up and downstream of the repeat
    let mut ref_pos = read.target_start;
    let alignment = read.alignment.expect("Unable to access alignment");
    let cs = alignment.cs.expect("Unable to get the cs field");

    // Get compiled regex from static storage (compiled once, reused across all calls)
    let re = CS_REGEX.get_or_init(|| Regex::new(r"(:\d+)|(\*\w+)|(\+\w+)|(-\w+)").unwrap());

    // Build result string directly instead of using Vec + join for better performance
    let mut result = String::new();
    debug!(
        "{repeat}: Parsing CS tag for read at {ref_pos}:{cs}",
        ref_pos = ref_pos,
        cs = cs
    );
    let interval_around_junction =
        flanking as i32 - junction_window..=flanking as i32 + junction_window;
    for cap in re.captures_iter(&cs) {
        let op = &cap[0].chars().next().unwrap();
        match op {
            ':' => {
                // match consumes the reference (and the read)
                ref_pos += cap[0][1..]
                    .parse::<i32>()
                    .expect("Unable to parse length from CS':' operation");
            }
            '*' => {
                // mismatch consumes the reference (and the read)
                // the cs tag is of the form *na, where n is the ref nucleotide and a the read nucleotide
                // therefore the number of nucleotides to advance is half the length of sequence from this cs operation
                ref_pos += cap[0][1..].len() as i32 / 2;
            }
            '-' => {
                // deletion consumes the reference
                // the cs tag is of the form -gga, where gga is the deleted sequence
                // therefore the number of nucleotides to advance is the length of sequence from this cs operation
                ref_pos += cap[0][1..].len() as i32;
            }
            '+' => {
                // insertion consumes the read
                // we only care about insertions that are within +/-10 bases of the repeat locus that was excised from the reference
                // this is the ref_pos
                // the cs tag is of the form +aaa, where aaa is the inserted sequence
                // if the insertion is at least the minimum length, it is added to the result
                if cap[0][1..].len() >= minlen && interval_around_junction.contains(&ref_pos) {
                    result.push_str(&cap[0][1..]);
                } else if cap[0][1..].len() >= minlen {
                    debug!(
                        "{repeat}: Insertion at {} is too far from the junction to be considered: {}",
                        ref_pos,
                        &cap[0][1..],
                    );
                }
            }
            _ => {
                // error
                panic!("Unexpected operation in cs tag: {op}");
            }
        }
    }
    if !result.is_empty() {
        Some(result)
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::consensus::Consensus;

    fn consensus_of_len(len: usize) -> Consensus {
        Consensus { seq: Some("A".repeat(len)), ..Default::default() }
    }

    #[test]
    fn test_expansion_outlier_flagged() {
        // two called alleles ~30 bp; two reads >60 bp (2x the longer allele) -> flagged
        let consenses = vec![consensus_of_len(30), consensus_of_len(30)];
        let insertions = vec![
            "A".repeat(28),
            "A".repeat(30),
            "A".repeat(5483),
            "A".repeat(3000),
        ];
        assert_eq!(expansion_outliers(&insertions, &consenses).len(), 2);
    }

    #[test]
    fn test_expansion_outlier_single_read_not_flagged() {
        // only one read exceeds 2x the longer allele -> below the 2-read threshold (artifact case)
        let consenses = vec![consensus_of_len(30), consensus_of_len(30)];
        let insertions = vec!["A".repeat(28), "A".repeat(30), "A".repeat(474)];
        assert!(expansion_outliers(&insertions, &consenses).is_empty());
    }

    #[test]
    fn test_length_discordant() {
        assert!(length_discordant(100, 250)); // 2.5x -> discordant
        assert!(length_discordant(0, 50)); // one allele uncalled, other long -> discordant
        assert!(!length_discordant(100, 150)); // 1.5x -> concordant
        assert!(!length_discordant(0, 0)); // both uncalled -> not discordant
        assert!(!length_discordant(100, 200)); // exactly 2x -> not over the threshold
    }

    #[test]
    fn test_expansion_outlier_not_flagged_when_alleles_long() {
        // the expansion is already captured as an allele; no read is 2x longer -> not flagged
        let consenses = vec![consensus_of_len(30), consensus_of_len(3000)];
        let insertions = vec!["A".repeat(30), "A".repeat(2900), "A".repeat(3100)];
        assert!(expansion_outliers(&insertions, &consenses).is_empty());
    }

    #[test]
    fn test_parse_cs() {
        let bam = String::from("test_data/small-test-phased.bam");
        let fasta = String::from("test_data/chr7.fa.gz");
        let repeat = crate::repeats::RepeatInterval {
            chrom: "chr7".into(),
            start: 154654404,
            end: 154654432,
            created: None,
            id: None,
        };
        let flanking = 2000;
        let minlen = 1;
        let _support = 1;
        let unphased = false;
        let repeat_compressed_reference = repeat.make_repeat_compressed_sequence(&fasta, flanking);
        let mut bam = parse_bam::create_bam_reader(&bam, &fasta);
        let binding = crate::parse_bam::get_overlapping_reads(&mut bam, &repeat, unphased, 60, 10)
            .unwrap()
            .unwrap();
        let read = binding.phase1.first().expect("No reads found");
        let aligner = minimap2::Aligner::builder()
            .map_ont()
            .with_cigar()
            .with_seq(&repeat_compressed_reference)
            .expect("Unable to build index");
        let mapping = aligner.map(read.as_slice(), true, false, None, None, None).unwrap_or_else(|_| panic!("Unable to align read with seq {read:?} to repeat-compressed reference for {repeat}", read=read.to_ascii_uppercase()));

        let _insertion = parse_cs(
            mapping
                .first()
                .expect("Could not get first mapping")
                .clone(),
            minlen,
            flanking,
            30,
            &repeat,
        );
    }

    #[test]
    fn test_parse_cs_minlen_is_inclusive() {
        // a 3 bp and a 4 bp insertion at the junction (ref_pos == flanking): with minlen 4
        // only the 4 bp one counts, with minlen 3 both do
        let repeat = crate::repeats::RepeatInterval {
            chrom: "chr1".into(),
            start: 1000,
            end: 1010,
            created: None,
            id: None,
        };
        let flanking = 100;
        let mapping = |cs: &str| minimap2::Mapping {
            target_start: 0,
            alignment: Some(minimap2::Alignment {
                nm: 0,
                cigar: None,
                cigar_str: None,
                md: None,
                cs: Some(cs.to_string()),
                alignment_score: None,
            }),
            ..Default::default()
        };
        let cs = ":100+ccc+gggg:100";
        assert_eq!(parse_cs(mapping(cs), 4, flanking, 30, &repeat).as_deref(), Some("gggg"));
        assert_eq!(parse_cs(mapping(cs), 3, flanking, 30, &repeat).as_deref(), Some("cccgggg"));
        assert_eq!(parse_cs(mapping(cs), 5, flanking, 30, &repeat), None);
    }

    #[test]
    fn test_genotype_repeat() {
        let repeat = crate::repeats::RepeatInterval {
            chrom: "chr7".into(),
            start: 154654404,
            end: 154654432,
            created: None,
            id: None,
        };
        let args = Cli {
            bam: String::from("test_data/small-test-phased.bam"),
            fasta: String::from("test_data/chr7.fa.gz"),
            region: None,
            region_file: None,
            pathogenic: false,
            minlen: 1,
            support: 1,
            mapq: 10,
            somatic: false,
            unphased: None,
            find_outliers: false,
            untagged_baseline: crate::untagged::DEFAULT_BASELINE,
            min_haplotype_fraction: 0.1,
            threads: 1,
            sample: None,
            haploid: None,
            debug: false,
            sorted: false,
            consensus_reads: 20,
            max_number_reads: 60,
            max_locus: None,
            alignment_all: false,
            junction_window: 30,
            priority: crate::Priority::Balanced,
            ref_max_edits: -1,
            ref_edit_divisor: 0,
            ref_edit_inclusive: false,
            poa_medoid_seed: true,
            poa_trim_fraction: 0.35,
            poa_mismatch: 3,
            poa_gap: 2,
            poa_ties: crate::consensus::PoaTies::MedianLength,
            no_homozygous_snap: false,
            merge_similar_alleles: false,
            outlier_std_factor: 2.0,
            outlier_min_std: 2,
            dbscan_eps: crate::phase_insertions::DBSCAN_EPS,
            dbscan_length_weight: crate::phase_insertions::DBSCAN_LENGTH_WEIGHT,
            mode: crate::GenotypingMode::Sensitive,
            fast_flank: 10,
        };
        let mut bam = parse_bam::create_bam_reader(&args.bam, &args.fasta);
        let genotype = genotype_repeat(&repeat, &args, &mut bam);
        println!("{}", genotype.expect("Unable to genotype repeat"));
    }

    #[test]
    fn test_genotype_repeat_haploid() {
        let repeat = crate::repeats::RepeatInterval {
            chrom: "chr7".into(),
            start: 154654404,
            end: 154654432,
            created: None,
            id: None,
        };
        let args = Cli {
            bam: String::from("test_data/small-test-phased.bam"),
            fasta: String::from("test_data/chr7.fa.gz"),
            region: None,
            region_file: None,
            pathogenic: false,
            minlen: 1,
            support: 1,
            mapq: 10,
            somatic: false,
            unphased: Some(crate::PhasingStrategy::Ward),
            find_outliers: false,
            untagged_baseline: crate::untagged::DEFAULT_BASELINE,
            min_haplotype_fraction: 0.1,
            threads: 1,
            sample: None,
            haploid: Some(String::from("chr7")),
            debug: false,
            sorted: false,
            consensus_reads: 20,
            max_number_reads: 60,
            max_locus: None,
            alignment_all: false,
            junction_window: 30,
            priority: crate::Priority::Balanced,
            ref_max_edits: -1,
            ref_edit_divisor: 0,
            ref_edit_inclusive: false,
            poa_medoid_seed: true,
            poa_trim_fraction: 0.35,
            poa_mismatch: 3,
            poa_gap: 2,
            poa_ties: crate::consensus::PoaTies::MedianLength,
            no_homozygous_snap: false,
            merge_similar_alleles: false,
            outlier_std_factor: 2.0,
            outlier_min_std: 2,
            dbscan_eps: crate::phase_insertions::DBSCAN_EPS,
            dbscan_length_weight: crate::phase_insertions::DBSCAN_LENGTH_WEIGHT,
            mode: crate::GenotypingMode::Sensitive,
            fast_flank: 10,
        };
        let mut bam = parse_bam::create_bam_reader(&args.bam, &args.fasta);
        let genotype = genotype_repeat(&repeat, &args, &mut bam);
        println!("{}", genotype.expect("Unable to genotype repeat"));
    }

    #[test]
    fn test_genotype_repeat_unphased() {
        let args = Cli {
            bam: String::from("test_data/small-test-phased.bam"),
            fasta: String::from("test_data/chr7.fa.gz"),
            region: None,
            region_file: None,
            pathogenic: false,
            minlen: 1,
            support: 1,
            mapq: 10,
            somatic: false,
            unphased: Some(crate::PhasingStrategy::Ward),
            find_outliers: false,
            untagged_baseline: crate::untagged::DEFAULT_BASELINE,
            min_haplotype_fraction: 0.1,
            threads: 1,
            sample: None,
            haploid: None,
            debug: false,
            sorted: false,
            consensus_reads: 20,
            max_number_reads: 60,
            max_locus: None,
            alignment_all: false,
            junction_window: 30,
            priority: crate::Priority::Balanced,
            ref_max_edits: -1,
            ref_edit_divisor: 0,
            ref_edit_inclusive: false,
            poa_medoid_seed: true,
            poa_trim_fraction: 0.35,
            poa_mismatch: 3,
            poa_gap: 2,
            poa_ties: crate::consensus::PoaTies::MedianLength,
            no_homozygous_snap: false,
            merge_similar_alleles: false,
            outlier_std_factor: 2.0,
            outlier_min_std: 2,
            dbscan_eps: crate::phase_insertions::DBSCAN_EPS,
            dbscan_length_weight: crate::phase_insertions::DBSCAN_LENGTH_WEIGHT,
            mode: crate::GenotypingMode::Sensitive,
            fast_flank: 10,
        };
        let repeat = crate::repeats::RepeatInterval {
            chrom: "chr7".into(),
            start: 154654404,
            end: 154654432,
            created: None,
            id: None,
        };
        let mut bam = parse_bam::create_bam_reader(&args.bam, &args.fasta);
        let genotype = genotype_repeat(&repeat, &args, &mut bam);
        println!("{}", genotype.expect("Unable to genotype repeat"));
    }

    #[test]
    fn test_genotype_repeat_somatic() {
        let args = Cli {
            bam: String::from("test_data/small-test-phased.bam"),
            fasta: String::from("test_data/chr7.fa.gz"),
            region: None,
            region_file: None,
            pathogenic: false,
            minlen: 1,
            support: 1,
            mapq: 10,
            somatic: true,
            unphased: None,
            find_outliers: false,
            untagged_baseline: crate::untagged::DEFAULT_BASELINE,
            min_haplotype_fraction: 0.1,
            threads: 1,
            sample: None,
            haploid: None,
            debug: false,
            sorted: false,
            consensus_reads: 20,
            max_number_reads: 60,
            max_locus: None,
            alignment_all: false,
            junction_window: 30,
            priority: crate::Priority::Balanced,
            ref_max_edits: -1,
            ref_edit_divisor: 0,
            ref_edit_inclusive: false,
            poa_medoid_seed: true,
            poa_trim_fraction: 0.35,
            poa_mismatch: 3,
            poa_gap: 2,
            poa_ties: crate::consensus::PoaTies::MedianLength,
            no_homozygous_snap: false,
            merge_similar_alleles: false,
            outlier_std_factor: 2.0,
            outlier_min_std: 2,
            dbscan_eps: crate::phase_insertions::DBSCAN_EPS,
            dbscan_length_weight: crate::phase_insertions::DBSCAN_LENGTH_WEIGHT,
            mode: crate::GenotypingMode::Sensitive,
            fast_flank: 10,
        };
        let repeat = crate::repeats::RepeatInterval {
            chrom: "chr7".into(),
            start: 154654404,
            end: 154654432,
            created: None,
            id: None,
        };
        let mut bam = parse_bam::create_bam_reader(&args.bam, &args.fasta);
        let genotype = genotype_repeat(&repeat, &args, &mut bam);
        println!("{}", genotype.expect("Unable to genotype repeat"));
    }

    #[test]
    #[ignore = "requires network access to ftp.1000genomes.ebi.ac.uk - set TEST_REMOTE_BAM=1 to enable"]
    fn test_genotype_repeat_url() {
        if std::env::var("TEST_REMOTE_BAM").is_err() {
            return;
        }
        let args = Cli {
            bam: String::from(
                "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1KG_ONT_VIENNA/hg38/HG00096.hg38.cram",
            ),
            fasta: String::from("test_data/chr7.fa.gz"),
            region: None,
            region_file: None,
            pathogenic: false,
            minlen: 1,
            support: 1,
            mapq: 10,
            somatic: true,
            // this sample is aligned without HP tags, so only the unphased path returns reads
            unphased: Some(crate::PhasingStrategy::Ward),
            find_outliers: false,
            untagged_baseline: crate::untagged::DEFAULT_BASELINE,
            min_haplotype_fraction: 0.1,
            threads: 1,
            sample: None,
            haploid: None,
            debug: false,
            sorted: false,
            consensus_reads: 20,
            max_number_reads: 60,
            max_locus: None,
            alignment_all: false,
            junction_window: 30,
            priority: crate::Priority::Balanced,
            ref_max_edits: -1,
            ref_edit_divisor: 0,
            ref_edit_inclusive: false,
            poa_medoid_seed: true,
            poa_trim_fraction: 0.35,
            poa_mismatch: 3,
            poa_gap: 2,
            poa_ties: crate::consensus::PoaTies::MedianLength,
            no_homozygous_snap: false,
            merge_similar_alleles: false,
            outlier_std_factor: 2.0,
            outlier_min_std: 2,
            dbscan_eps: crate::phase_insertions::DBSCAN_EPS,
            dbscan_length_weight: crate::phase_insertions::DBSCAN_LENGTH_WEIGHT,
            mode: crate::GenotypingMode::Sensitive,
            fast_flank: 10,
        };

        let repeat = crate::repeats::RepeatInterval {
            chrom: "chr7".into(),
            start: 154654404,
            end: 154654432,
            created: None,
            id: None,
        };
        let mut bam = parse_bam::create_bam_reader(&args.bam, &args.fasta);
        let record = genotype_repeat(&repeat, &args, &mut bam).expect("Unable to genotype repeat");
        println!("{record}");
        assert!(
            record.alt_seq.is_some(),
            "Expected an alt allele to be called from the remote CRAM"
        );
        // the locus had 20 spanning MAPQ60 reads when this test was written; assert loosely
        // so a re-release of the file upstream does not break the test
        let support: usize =
            record.support.0.parse().unwrap_or_else(|_| {
                panic!("Expected a numeric SUP value, got {:?}", record.support.0)
            });
        assert!(support >= 5, "Expected at least 5 supporting reads, got {support}");
    }

    /// Phased-mode arguments for genotyping already-sliced reads (`--mode fast`)
    fn fast_phased_cli(support: usize) -> Cli {
        Cli {
            bam: String::from("test_data/small-test-phased.bam"),
            fasta: String::from("test_data/chr7.fa.gz"),
            region: None,
            region_file: None,
            pathogenic: false,
            minlen: 4,
            support,
            mapq: 10,
            somatic: false,
            unphased: None,
            find_outliers: false,
            untagged_baseline: crate::untagged::DEFAULT_BASELINE,
            min_haplotype_fraction: 0.1,
            threads: 1,
            sample: None,
            haploid: None,
            debug: false,
            sorted: false,
            consensus_reads: 20,
            max_number_reads: 60,
            max_locus: None,
            alignment_all: false,
            junction_window: 30,
            priority: crate::Priority::Balanced,
            ref_max_edits: -1,
            ref_edit_divisor: 0,
            ref_edit_inclusive: false,
            poa_medoid_seed: true,
            poa_trim_fraction: 0.35,
            poa_mismatch: 3,
            poa_gap: 2,
            poa_ties: crate::consensus::PoaTies::MedianLength,
            no_homozygous_snap: false,
            merge_similar_alleles: false,
            outlier_std_factor: 2.0,
            outlier_min_std: 2,
            dbscan_eps: crate::phase_insertions::DBSCAN_EPS,
            dbscan_length_weight: crate::phase_insertions::DBSCAN_LENGTH_WEIGHT,
            mode: crate::GenotypingMode::Fast,
            fast_flank: 20,
        }
    }

    /// Sliced reads: `n` copies of (CA)x per (phase, x) entry
    fn sliced_reads(spec: &[(usize, usize, usize)], ps: Option<u32>) -> parse_bam::Reads {
        let mut reads = parse_bam::Reads {
            phase0: vec![],
            phase1: vec![],
            phase2: vec![],
            ps,
            sliced: true,
            clipped: Default::default(),
            tagged: Default::default(),
            untagged_long: vec![],
        };
        for &(phase, copies, n) in spec {
            let target = match phase {
                1 => &mut reads.phase1,
                2 => &mut reads.phase2,
                _ => &mut reads.phase0,
            };
            target.extend((0..n).map(|_| b"CA".repeat(copies)));
            reads.tagged[phase] += n;
        }
        reads
    }

    fn test_repeat() -> crate::repeats::RepeatInterval {
        crate::repeats::RepeatInterval {
            chrom: "chr7".into(),
            start: 154654404,
            end: 154654432,
            created: None,
            id: None,
        }
    }

    /// (RB of the shorter allele, RB of the longer one)
    fn allele_lengths(record: &crate::vcf::VCFRecord) -> (i64, i64) {
        let a: i64 = record.full_length.0.parse().unwrap();
        let b: i64 = record.full_length.1.parse().unwrap();
        (a.min(b), a.max(b))
    }

    #[test]
    fn phased_run_uses_hp_tags_when_both_haplotypes_have_support() {
        let reads = sliced_reads(&[(1, 10, 4), (2, 20, 4), (0, 30, 6)], Some(7));
        let record =
            genotype_with_extracted_reads(&mut test_repeat(), reads, &fast_phased_cli(3)).unwrap();
        assert!(!record.flags.contains("UNPHASED_FALLBACK"));
        assert_eq!(record.ps, Some(7));
        // the untagged reads do not take part
        assert_eq!(allele_lengths(&record), (20, 40));
    }

    #[test]
    fn phased_run_flags_long_untagged_reads_without_changing_the_call() {
        // alleles of 20 and 40 bp; two untagged reads of 200 bp passed the CIGAR screen
        let mut reads = sliced_reads(&[(1, 10, 5), (2, 20, 5)], Some(7));
        reads.untagged_long = vec![b"CA".repeat(100); 2];
        let record =
            genotype_with_extracted_reads(&mut test_repeat(), reads, &fast_phased_cli(3)).unwrap();
        assert!(record.flags.contains("EXPANSION_OUTLIER"), "{}", record.flags);
        assert_eq!(record.outliers.matches(&"CA".repeat(100)).count(), 2);
        assert_eq!(allele_lengths(&record), (20, 40));
        assert_eq!(record.ps, Some(7));
    }

    #[test]
    fn phased_run_flags_long_reads_within_a_haplotype() {
        // haplotype 2 is called at 40 bp, but two of its reads carry 300 bp
        let reads = sliced_reads(&[(1, 10, 5), (2, 20, 6), (2, 150, 2)], Some(7));
        let record =
            genotype_with_extracted_reads(&mut test_repeat(), reads, &fast_phased_cli(3)).unwrap();
        assert!(record.flags.contains("EXPANSION_OUTLIER"), "{}", record.flags);
        assert_eq!(allele_lengths(&record), (20, 40));
    }

    #[test]
    fn phased_run_does_not_flag_a_single_long_read() {
        let mut reads = sliced_reads(&[(1, 10, 5), (2, 20, 5)], Some(7));
        reads.untagged_long = vec![b"CA".repeat(100)];
        let record =
            genotype_with_extracted_reads(&mut test_repeat(), reads, &fast_phased_cli(3)).unwrap();
        assert!(!record.flags.contains("EXPANSION_OUTLIER"), "{}", record.flags);
        assert!(record.outliers.is_empty());
    }

    /// Modelled on C9orf72 in a carrier: both haplotypes tagged with normal-length reads, the
    /// expansion carried by untagged reads, 3 spanning (7 kb) and 15 clipped at 6 kb.
    fn c9_like_reads(untagged_clipped: usize) -> parse_bam::Reads {
        let mut reads = sliced_reads(&[(1, 42, 6), (2, 42, 7), (0, 42, 2), (0, 3500, 3)], Some(7));
        reads.tagged[0] += untagged_clipped;
        reads.clipped[0] = vec![6000; untagged_clipped];
        reads
    }

    #[test]
    fn untagged_expansion_overrides_the_phased_call() {
        let record = genotype_with_extracted_reads(
            &mut test_repeat(),
            c9_like_reads(15),
            &fast_phased_cli(3),
        )
        .unwrap();
        assert!(record.flags.contains("UNTAGGED_FALLBACK"), "{}", record.flags);
        assert_eq!(record.ps, None);
        assert_eq!(allele_lengths(&record), (84, 7000));
    }

    #[test]
    fn clipped_untagged_reads_at_a_normal_untagged_share_keep_the_phased_call() {
        // the same clips, but untagged reads are as common as in the rest of the sample
        let mut cli = fast_phased_cli(3);
        cli.untagged_baseline = 0.5;
        let record =
            genotype_with_extracted_reads(&mut test_repeat(), c9_like_reads(15), &cli).unwrap();
        assert!(!record.flags.contains("UNTAGGED_FALLBACK"), "{}", record.flags);
        assert!(record.flags.contains("UNSPANNED_EXPANSION"), "{}", record.flags);
        assert_eq!(record.ps, Some(7));
    }

    #[test]
    fn many_untagged_reads_like_the_called_alleles_keep_the_phased_call() {
        // a phase-block edge: half the reads untagged, but they look like the tagged ones
        let reads = sliced_reads(&[(1, 10, 5), (2, 20, 5), (0, 10, 5), (0, 20, 5)], Some(7));
        let record =
            genotype_with_extracted_reads(&mut test_repeat(), reads, &fast_phased_cli(3)).unwrap();
        assert!(!record.flags.contains("UNTAGGED_FALLBACK"), "{}", record.flags);
        assert_eq!(record.ps, Some(7));
        assert_eq!(allele_lengths(&record), (20, 40));
    }

    #[test]
    fn untagged_excess_is_relative_to_the_sample() {
        // 20 of 38 reads untagged
        assert!(untagged_excess([20, 6, 12], 0.1, 3));
        assert!(!untagged_excess([20, 6, 12], 0.4, 3));
        // 4 of 40 (10%) at a 5% baseline is 2x, but not 15 points above it
        assert!(!untagged_excess([4, 18, 18], 0.05, 3));
        // fewer than --support untagged reads
        assert!(!untagged_excess([2, 1, 1], 0.05, 3));
    }

    #[test]
    fn phased_run_without_tagged_reads_is_split_by_clustering() {
        // a run of homozygosity: plenty of reads, none of them HP-tagged
        let reads = sliced_reads(&[(0, 10, 5), (0, 20, 5)], None);
        let record =
            genotype_with_extracted_reads(&mut test_repeat(), reads, &fast_phased_cli(3)).unwrap();
        assert!(record.flags.contains("UNPHASED_FALLBACK"), "{}", record.flags);
        assert_eq!(record.ps, None);
        assert_eq!(allele_lengths(&record), (20, 40));
    }

    #[test]
    fn phased_run_pools_untagged_reads_when_a_haplotype_lacks_support() {
        // 2 tagged reads per haplotype (support 3), the rest untagged
        let reads = sliced_reads(&[(1, 10, 2), (2, 20, 2), (0, 10, 4), (0, 20, 4)], Some(7));
        let record =
            genotype_with_extracted_reads(&mut test_repeat(), reads, &fast_phased_cli(3)).unwrap();
        assert!(record.flags.contains("UNPHASED_FALLBACK"));
        assert_eq!(record.ps, None);
        assert_eq!(
            record.support.0.parse::<usize>().unwrap() + record.support.1.parse::<usize>().unwrap(),
            12
        );
        assert_eq!(allele_lengths(&record), (20, 40));
    }

    #[test]
    fn phased_run_with_enough_tags_but_too_few_spanning_reads_is_a_no_call() {
        // haplotype 2 has 10 tagged reads, of which only 2 span the repeat: the tags are fine,
        // so its short count says nothing about phasing and the reads are not pooled
        let mut reads = sliced_reads(&[(1, 10, 10), (2, 20, 2), (0, 10, 4)], Some(7));
        reads.tagged[2] = 10;
        let record =
            genotype_with_extracted_reads(&mut test_repeat(), reads, &fast_phased_cli(3)).unwrap();
        assert!(!record.flags.contains("UNPHASED_FALLBACK"));
        assert_eq!(record.allele, (".".to_string(), ".".to_string()));
    }

    #[test]
    fn clips_next_to_a_measured_allele_raise_no_unspanned_flag() {
        // alleles of 20 and 40 bp, both spanned; haplotype 2's reads clip at 150 bp, which is
        // not more than UNSPANNED_MARGIN past its allele
        let mut reads = sliced_reads(&[(1, 10, 5), (2, 20, 5)], Some(7));
        reads.clipped[2] = vec![150; 4];
        let record =
            genotype_with_extracted_reads(&mut test_repeat(), reads, &fast_phased_cli(3)).unwrap();
        assert!(!record.flags.contains("UNSPANNED_EXPANSION"));
        assert_eq!(allele_lengths(&record), (20, 40));
    }

    #[test]
    fn clips_past_a_called_allele_raise_the_unspanned_flag() {
        // haplotype 2 is called at 40 bp from spanning reads, but 3 of its reads clip at 2 kb:
        // the called allele is likely too short
        let mut reads = sliced_reads(&[(1, 10, 5), (2, 20, 5)], Some(7));
        reads.clipped[2] = vec![2000; 3];
        reads.clipped[1] = vec![150];
        let record =
            genotype_with_extracted_reads(&mut test_repeat(), reads, &fast_phased_cli(3)).unwrap();
        assert!(
            record
                .flags
                .contains("UNSPANNED_EXPANSION=3;UNSPANNED_LEN=2000,2000")
        );
    }

    #[test]
    fn clips_at_a_half_call_all_count() {
        // a 1/. where the second cluster's consensus failed (RFC1 in the R9 panel, 3802,.):
        // the missing allele's length is unknown, so clips shorter than the called one count too
        let called =
            crate::consensus::Consensus { seq: Some("A".repeat(3802)), ..Default::default() };
        let unresolved = crate::consensus::Consensus::default();
        let clips = [1500, 2600, 3000, 4100];
        assert_eq!(unspanned_clips(&clips, &[&called, &unresolved]).len(), 4);
        assert_eq!(unspanned_clips(&clips, &[&called]), vec![4100]);
    }

    #[test]
    fn unspanned_info_reports_count_and_length_bounds() {
        assert_eq!(unspanned_info(&[150, 150], 3), None);
        assert_eq!(unspanned_info(&[], 0), None);
        assert_eq!(
            unspanned_info(&[2600, 1500, 9000, 3000], 3).as_deref(),
            Some("UNSPANNED_EXPANSION=4;UNSPANNED_LEN=2600,9000")
        );
    }

    #[test]
    fn a_single_read_call_reports_its_clips() {
        // --support 1: one untagged spanning read is reported as the first allele only, so the
        // clip points to the unresolved second one
        let mut reads = sliced_reads(&[(0, 10, 1)], Some(7));
        reads.clipped[0] = vec![150];
        let record =
            genotype_with_extracted_reads(&mut test_repeat(), reads, &fast_phased_cli(1)).unwrap();
        assert!(
            record
                .flags
                .contains("UNSPANNED_EXPANSION=1;UNSPANNED_LEN=150,150")
        );
    }

    fn called(len: usize, median: usize) -> crate::consensus::Consensus {
        crate::consensus::Consensus {
            seq: Some("A".repeat(len)),
            median_length: median,
            support: 10,
            ..Default::default()
        }
    }

    #[test]
    fn alleles_apart_only_in_their_consensus_are_snapped_to_one() {
        let (repeat, args) = (test_repeat(), fast_phased_cli(3));
        let none: [&[String]; 2] = [&[], &[]];
        let lengths = |c: &[crate::consensus::Consensus]| {
            (c[0].seq.as_ref().unwrap().len(), c[1].seq.as_ref().unwrap().len())
        };
        // 16,15 with both read groups at a median of 15: one allele, the one of 15
        let mut c = [called(16, 15), called(15, 15)];
        snap_homozygous(&mut c, none, &repeat, &args);
        assert_eq!(lengths(&c), (15, 15));
        // medians apart: a real difference, left alone
        let mut c = [called(16, 16), called(15, 15)];
        snap_homozygous(&mut c, none, &repeat, &args);
        assert_eq!(lengths(&c), (16, 15));
        // consensus lengths too far apart, left alone
        let mut c = [called(18, 15), called(15, 15)];
        snap_homozygous(&mut c, none, &repeat, &args);
        assert_eq!(lengths(&c), (18, 15));
        // both a base long: the reads of both groups together give the median length
        let reads: Vec<String> = vec!["A".repeat(15); 6];
        let mut c = [called(16, 15), called(16, 15)];
        snap_homozygous(&mut c, [&reads[..3], &reads[3..]], &repeat, &args);
        assert_eq!(lengths(&c), (15, 15));
        // and the switch turns it off
        let off = Cli { no_homozygous_snap: true, ..fast_phased_cli(3) };
        let mut c = [called(16, 15), called(15, 15)];
        snap_homozygous(&mut c, none, &repeat, &off);
        assert_eq!(lengths(&c), (16, 15));
    }

    #[test]
    fn a_no_call_reports_all_its_clips() {
        let mut reads = sliced_reads(&[(1, 10, 1)], Some(7));
        reads.clipped[0] = vec![150; 3];
        let record =
            genotype_with_extracted_reads(&mut test_repeat(), reads, &fast_phased_cli(3)).unwrap();
        assert_eq!(record.allele, (".".to_string(), ".".to_string()));
        assert!(
            record
                .flags
                .contains("UNSPANNED_EXPANSION=3;UNSPANNED_LEN=150,150")
        );
    }

    #[test]
    fn phased_run_with_too_few_reads_in_all_is_a_no_call() {
        let reads = sliced_reads(&[(1, 10, 1), (0, 20, 1)], Some(7));
        let record =
            genotype_with_extracted_reads(&mut test_repeat(), reads, &fast_phased_cli(3)).unwrap();
        assert!(!record.flags.contains("UNPHASED_FALLBACK"));
        assert_eq!(record.allele, (".".to_string(), ".".to_string()));
    }

    #[test]
    fn phased_half_call_takes_precedence_over_pooling() {
        // #34: haplotype 2 has no spanning reads but its reads clip at the repeat
        let mut reads = sliced_reads(&[(1, 10, 4), (0, 20, 6)], Some(7));
        reads.clipped[2] = vec![5000; 3];
        let record =
            genotype_with_extracted_reads(&mut test_repeat(), reads, &fast_phased_cli(3)).unwrap();
        assert!(!record.flags.contains("UNPHASED_FALLBACK"));
        assert_eq!(record.ps, Some(7));
        assert_eq!(record.allele.1, ".");
    }
}
