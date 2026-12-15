use crate::bam_pool::BamReaderPool;
use crate::batching::{Batch, create_batches};
use crate::repeats::RepeatIntervalIterator;
use indicatif::{ProgressBar, ProgressStyle};
use log::{debug, error, info};
use rayon::prelude::*;
use rust_htslib::bam::{self, Read, ext::BamRecordExtensions};
use std::collections::BTreeMap;
use std::io;
use std::io::Write;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::mpsc;

/// Loci left out of the VCF because of an error (reads that could not be fetched or read,
/// a reference sequence that could not be retrieved, ...). Any makes the run exit non-zero:
/// an incomplete VCF must not look like a finished one.
static FAILED_LOCI: AtomicUsize = AtomicUsize::new(0);

fn locus_failed(n: usize) {
    FAILED_LOCI.fetch_add(n, Ordering::Relaxed);
}

use crate::{
    Cli, genotype, parse_bam,
    utils::{check_files_exist, human_compare},
};

/// Per-target bookkeeping while scanning a batch: which of the batch's stored records
/// overlap this target, and whether any of them showed a length difference (QUICKREF).
struct TargetInfo {
    has_variation: bool,
    record_indices: Vec<usize>,
    /// reads ending in a large clip at the repeat (#34)
    clipped: usize,
}

/// Extra attempts at a batch whose reads could not be fetched or read, and the pause before
/// the first; each further pause is twice as long (5, 10, 20 s). Aimed at remote files, where
/// a fetch can fail on a passing network or server problem.
const BATCH_RETRIES: u32 = 3;
const RETRY_DELAY: std::time::Duration = std::time::Duration::from_secs(5);

/// Run `attempt` until it succeeds or `retries` extra attempts have failed, pausing before
/// each retry. `attempt` gets the number of earlier failures. Returns the last error.
fn with_retries<T>(
    retries: u32,
    delay: std::time::Duration,
    what: &str,
    mut attempt: impl FnMut(u32) -> Result<T, String>,
) -> Result<T, String> {
    let mut tried = 0;
    loop {
        match attempt(tried) {
            Ok(v) => return Ok(v),
            Err(e) if tried < retries => {
                let pause = delay * 2u32.pow(tried);
                tried += 1;
                // shown without RUST_LOG: a retry is worth seeing in a workflow log
                eprintln!("WARNING: {what} failed ({e}); retry {tried} of {retries} in {pause:?}");
                std::thread::sleep(pause);
            }
            Err(e) => return Err(e),
        }
    }
}

/// Genotype a batch, retrying with a newly opened reader when its reads could not be read:
/// after a failed fetch or read the reader's stream may be unusable. The new reader replaces
/// the old one for the batches that follow. Every locus of the batch ends up either in the
/// result or counted as failed, once.
fn genotype_batch(
    batch: &Batch,
    bam: &mut bam::IndexedReader,
    args: &Cli,
    reopen: impl Fn() -> bam::IndexedReader,
) -> Vec<crate::vcf::VCFRecord> {
    let what = format!("batch {}:{}-{}", batch.chromosome, batch.start, batch.end);
    let result = with_retries(BATCH_RETRIES, retry_delay(), &what, |tried| {
        if tried > 0 {
            *bam = reopen();
        }
        process_batch(batch, bam, args)
    });
    match result {
        Ok((records, failed)) => {
            locus_failed(failed);
            records
        }
        Err(e) => {
            error!("Failed processing {what}: {e}");
            locus_failed(batch.repeats.len());
            Vec::new()
        }
    }
}

/// The pause before the first retry. STRDUST_RETRY_DELAY_MS overrides it, so that tests of
/// the failure path do not wait.
fn retry_delay() -> std::time::Duration {
    std::env::var("STRDUST_RETRY_DELAY_MS")
        .ok()
        .and_then(|v| v.parse().ok())
        .map(std::time::Duration::from_millis)
        .unwrap_or(RETRY_DELAY)
}

/// Process a batch of nearby STR targets with optimized single-fetch approach
///
/// This function:
/// 1. Fetches all reads in the batch region once
/// 2. Filters to only store reads overlapping at least one target
/// 3. Performs QUICKREF screening (CIGAR-only check) for reference calls
/// 4. Extracts sequences only for targets that need full genotyping
///
/// Returns vector of VCF records in the same order as batch.repeats
fn process_batch(
    batch: &Batch,
    bam: &mut bam::IndexedReader,
    args: &Cli,
) -> Result<(Vec<crate::vcf::VCFRecord>, usize), String> {
    // Get chromosome tid and do fetch in one scope
    let tid = match bam.header().tid(batch.chromosome.as_bytes()) {
        Some(t) => t,
        None => return Err(format!("Invalid chromosome {}", batch.chromosome)),
    };

    // Single fetch for entire batch region
    bam.fetch((tid, batch.start, batch.end)).map_err(|err| {
        format!(
            "Failure to extract reads from bam for batch {}:{}-{}:\n{err}",
            batch.chromosome, batch.start, batch.end
        )
    })?;

    let mut filtered_records = Vec::new();
    let mut target_info: std::collections::HashMap<usize, TargetInfo> =
        std::collections::HashMap::new();

    // Single pass: check overlaps, do CIGAR check, store only relevant records
    for record_result in bam.rc_records() {
        let record_rc = record_result.map_err(|err| {
            format!(
                "Error reading BAM file in batch {}:{}-{}:\n{err}",
                batch.chromosome, batch.start, batch.end
            )
        })?;

        // a poorly mapped read is dropped here rather than at genotyping time, so it does
        // not count towards a target's QUICKREF verdict either
        if record_rc.mapq() < args.mapq {
            continue;
        }

        let read_start = record_rc.reference_start() as u32;
        let read_end = record_rc.reference_end() as u32;

        let mut overlaps_any = false;
        let future_idx = filtered_records.len();

        // Check all targets for overlap
        // Repeats are sorted by start position, so we can break early
        for (target_idx, target) in batch.repeats.iter().enumerate() {
            // target.start is 1-based and target.end inclusive, read_start/read_end 0-based
            // half-open: the repeat occupies [target.start - 1, target.end)
            // Early exit: if repeat starts after read ends, no subsequent repeats will overlap
            if target.start > read_end {
                break;
            }

            if read_start < target.end && read_end >= target.start {
                overlaps_any = true;

                let info = target_info.entry(target_idx).or_insert_with(|| TargetInfo {
                    has_variation: false,
                    record_indices: Vec::new(),
                    clipped: 0,
                });

                info.record_indices.push(future_idx);
                if parse_bam::repeat_clip(&record_rc, &target.chrom, target.start, target.end)
                    .is_some()
                {
                    info.clipped += 1;
                }

                // QUICKREF: CIGAR check (only if not already found variation and alignment_all is not set)
                // When --alignment-all is set, skip QUICKREF optimization to force full alignment
                if !args.alignment_all && !info.has_variation {
                    // The interval only, and an exact match only. Both halves were swept
                    // against the GIAB HG002 truth set and left where they are:
                    //  - padding the interval (+/-15) without a matching tolerance removes
                    //    1,310 firings of which 97.6% were correct, costing 1.2 points,
                    //    because a repeat nearly always has indel noise near its boundary;
                    //  - a tolerance of 3 raises firing from 4.6% to 29% of loci at 96.7%
                    //    precision, but flattens genuine 1-3 bp alleles into reference,
                    //    which is the wrong trade for a length genotyper.
                    // QUICKREF is right ~98% of the time when it fires, so firing *less*
                    // costs more than the coordinate bug it was meant to fix (see #30).
                    let diff = parse_bam::calculate_all_length_diff_from_cigar(
                        &record_rc,
                        target.start,
                        target.end,
                    );
                    if diff.abs() > args.quickref_tolerance() {
                        info.has_variation = true;
                    }
                }
            }
        }

        // Only store record if it overlaps at least one target
        // Convert Rc<Record> to owned Record for storage
        if overlaps_any {
            filtered_records.push((*record_rc).clone());
        }
    }

    // Process each target based on what we learned
    let mut results = Vec::new();
    // loci left out for an error that retrying would not fix
    let mut failed = 0;

    for (target_idx, repeat) in batch.repeats.iter().enumerate() {
        match target_info.get(&target_idx) {
            None => {
                // No overlapping reads - use existing function to handle this case
                let mut repeat_mut = repeat.clone();
                if args.debug {
                    repeat_mut.set_time_stamp();
                }
                match genotype::genotype_repeat_singlethreaded(&mut repeat_mut, args, bam) {
                    Ok(vcf_record) => results.push(vcf_record),
                    // reads that could not be fetched or read: the batch is retried
                    Err(e) => return Err(e),
                }
            }
            // --support reads clipped at the repeat may mean an allele the reads do not span,
            // so the locus is genotyped rather than assumed reference (#34)
            Some(info)
                if !args.alignment_all && !info.has_variation && info.clipped < args.support =>
            {
                // QUICKREF: every inspected read was reference-like within
                // --quickref-tolerance, and enough of them were inspected - output 0|0
                // immediately. Only use this path if --alignment-all is NOT set
                let mut repeat_mut = repeat.clone();
                if args.debug {
                    repeat_mut.set_time_stamp();
                }

                // Get reference sequence
                let fasta_reader = rust_htslib::faidx::Reader::from_path(&args.fasta)
                    .unwrap_or_else(|_| panic!("Failed to open FASTA file: {}", args.fasta));

                let repeat_ref_seq =
                    match repeat_mut.reference_repeat_sequence_with_reader(&fasta_reader) {
                        Some(seq) => seq,
                        None => {
                            error!("Cannot get reference sequence for {repeat}");
                            failed += 1;
                            continue;
                        }
                    };

                let flags = vec!["QUICKREF".to_string()];
                let vcf_record = crate::vcf::VCFRecord::quick_reference(
                    &repeat_mut,
                    &repeat_ref_seq,
                    flags,
                    args,
                );
                results.push(vcf_record);
            }
            Some(info) => {
                // Needs full genotyping: extract sequences from filtered records.
                // In --fast mode the repeat allele is cut straight out of the alignment;
                // if too few reads span the locus that way we fall back to re-aligning
                // whole reads, which can still genotype clipped/non-spanning reads.
                let mut reads =
                    collect_reads(&filtered_records, info, repeat, args, args.is_fast_mode());
                if args.is_fast_mode() && !enough_support(&reads, repeat, args) {
                    debug!("{repeat}: too few spanning reads for --fast, using alignment");
                    reads = collect_reads(&filtered_records, info, repeat, args, false);
                }

                // Check if we have enough reads
                if reads.is_empty() {
                    if args.is_unphased() {
                        debug!("Cannot genotype {repeat}: no reads found");
                    } else {
                        debug!(
                            "Cannot genotype {repeat}: no phased reads found. Use --unphased to genotype unphased reads."
                        );
                    }
                    // Use existing function to create missing genotype VCF record
                    let mut repeat_mut = repeat.clone();
                    if args.debug {
                        repeat_mut.set_time_stamp();
                    }
                    match genotype::genotype_repeat_singlethreaded(&mut repeat_mut, args, bam) {
                        Ok(vcf_record) => results.push(vcf_record),
                        Err(e) => return Err(e),
                    }
                    continue;
                }

                // Apply downsampling if needed
                if args.max_number_reads != -1 {
                    let max_reads = args.max_number_reads as usize;
                    parse_bam::downsample_reads_inplace(&mut reads.phase0, max_reads);
                    parse_bam::downsample_reads_inplace(&mut reads.phase1, max_reads / 2);
                    parse_bam::downsample_reads_inplace(&mut reads.phase2, max_reads / 2);
                }

                // Call the genotyping with the extracted reads
                let mut repeat_mut = repeat.clone();
                if args.debug {
                    repeat_mut.set_time_stamp();
                }
                match genotype::genotype_with_extracted_reads(&mut repeat_mut, reads, args) {
                    Ok(vcf_record) => results.push(vcf_record),
                    Err(e) => {
                        error!("Problem processing {repeat}: {e}");
                        failed += 1;
                    }
                }
            }
        }
    }

    Ok((results, failed))
}

/// Gather the per-haplotype sequences of one target from the batch's records.
///
/// With `sliced` the repeat allele is cut straight out of each read's alignment
/// (`--fast`) and reads that do not span the locus are dropped; otherwise the whole read
/// sequence is stored for re-alignment to the repeat-compressed reference.
///
/// Reads go to phase 0 with `--unphased`, on a `--haploid` chromosome, and when they carry no
/// usable HP tag: none at all, or one from another phase set than the one most tagged reads
/// at the locus carry, since HP=1 in one phase block need not be HP=1 in the next.
fn collect_reads(
    filtered_records: &[bam::Record],
    info: &TargetInfo,
    repeat: &crate::repeats::RepeatInterval,
    args: &Cli,
    sliced: bool,
) -> parse_bam::Reads {
    let mut reads = parse_bam::Reads {
        phase0: Vec::new(),
        phase1: Vec::new(),
        phase2: Vec::new(),
        ps: None,
        sliced,
        clipped: Default::default(),
        tagged: Default::default(),
        untagged_long: Vec::new(),
    };
    let records = || {
        info.record_indices
            .iter()
            .map(|&idx| &filtered_records[idx])
    };
    // a --haploid chromosome has a single haplotype, so its reads are pooled in phase 0
    // regardless of any HP tags they carry - that is where the genotyper looks for them
    let pooled = args.is_unphased() || crate::vcf::chrom_is_haploid(args, &repeat.chrom);
    let main_ps = if pooled {
        None
    } else {
        parse_bam::main_phase_set(records())
    };
    if !pooled {
        reads.ps = main_ps;
        // once per locus: with --mode fast a locus can be collected a second time, unsliced
        if log::log_enabled!(log::Level::Debug) && sliced == args.is_fast_mode() {
            log_read_origins(records(), repeat, main_ps, sliced, args.fast_flank);
        }
    }

    // A supplementary alignment whose read also has its primary alignment at the locus is the
    // same molecule seen twice: it is left out, so that a read is counted once towards support
    // and in the clustering. On its own it still reports the locus. The two are matched by
    // their SA tags (parse_bam::molecule_id), not by name, which is not decoded from CRAM.
    // Secondary alignments are left out altogether: they have no SA tag to match, and with
    // MAPQ 0 the --mapq filter removes nearly all of them anyway.
    let primaries: std::collections::HashSet<u64> = records()
        .filter(|r| !r.is_secondary() && !r.is_supplementary())
        .filter_map(|r| parse_bam::molecule_id(r, &repeat.chrom))
        .collect();

    // phased runs only: CIGAR estimates of the allele length per haplotype, and of the untagged
    // reads with their index in phase0, to pick the untagged reads worth extracting
    let mut tagged_estimates: [Vec<usize>; 3] = Default::default();
    let mut untagged_estimates: Vec<(usize, usize)> = vec![];

    for record in records() {
        if record.is_secondary()
            || record.is_supplementary()
                && parse_bam::molecule_id(record, &repeat.chrom)
                    .is_some_and(|id| primaries.contains(&id))
        {
            continue;
        }
        let phase = if pooled {
            0
        } else {
            parse_bam::phase_in(record, main_ps)
        };
        reads.tagged[phase] += 1;
        // counted before slicing drops the read: a read clipped at the repeat is exactly the
        // kind that cannot report an allele, and its haplotype is what the count is for
        if let Some(clip) = parse_bam::repeat_clip(record, &repeat.chrom, repeat.start, repeat.end)
        {
            reads.clipped[phase].push(clip);
        }
        if !pooled {
            let estimate = if sliced {
                None // taken from the sliced sequence itself below
            } else {
                parse_bam::repeat_sequence_from_alignment(
                    record,
                    repeat.start,
                    repeat.end,
                    args.fast_flank,
                )
                .map(|s| s.len())
            };
            if let Some(len) = estimate {
                record_estimate(&mut tagged_estimates, &mut untagged_estimates, &reads, phase, len);
            }
        }
        let seq = if sliced {
            match parse_bam::repeat_sequence_from_alignment(
                record,
                repeat.start,
                repeat.end,
                args.fast_flank,
            ) {
                Some(seq) => seq,
                // read does not span the locus (or is clipped into it): it cannot report
                // an allele length, so it is dropped
                None => continue,
            }
        } else {
            record.seq().as_bytes()
        };
        if !pooled && sliced {
            record_estimate(
                &mut tagged_estimates,
                &mut untagged_estimates,
                &reads,
                phase,
                seq.len(),
            );
        }
        match phase {
            1 => reads.phase1.push(seq),
            2 => reads.phase2.push(seq),
            _ => reads.phase0.push(seq),
        }
    }
    if !pooled {
        reads.untagged_long =
            long_untagged(&mut tagged_estimates, &untagged_estimates, &reads.phase0);
    }
    reads
}

/// An untagged read is extracted for EXPANSION_OUTLIER when its CIGAR estimate exceeds this
/// many times the longer haplotype's median estimate. Looser than the 2x of the flag itself,
/// because a CIGAR is a rougher measure than the extracted allele the flag is decided on.
const UNTAGGED_SCREEN_RATIO: f64 = 1.5;

/// Note a read's CIGAR estimate of its allele length: per haplotype for a tagged read, with
/// the index it is about to get in phase0 for an untagged one.
fn record_estimate(
    tagged: &mut [Vec<usize>; 3],
    untagged: &mut Vec<(usize, usize)>,
    reads: &parse_bam::Reads,
    phase: usize,
    len: usize,
) {
    if phase == 0 {
        untagged.push((reads.phase0.len(), len));
    } else {
        tagged[phase].push(len);
    }
}

/// Copies of the untagged reads that could be more than twice as long as the longer allele,
/// judged on CIGAR estimates (see [`parse_bam::Reads::untagged_long`]). Without any spanning
/// tagged read to compare with, every untagged read that spans the locus qualifies.
fn long_untagged(
    tagged: &mut [Vec<usize>; 3],
    untagged: &[(usize, usize)],
    phase0: &[Vec<u8>],
) -> Vec<Vec<u8>> {
    let median = |v: &mut Vec<usize>| {
        v.sort_unstable();
        v.get(v.len() / 2).copied().unwrap_or(0)
    };
    let longer = median(&mut tagged[1]).max(median(&mut tagged[2])) as f64;
    untagged
        .iter()
        .filter(|&&(_, len)| len as f64 > UNTAGGED_SCREEN_RATIO * longer)
        .map(|&(idx, _)| phase0[idx].clone())
        .collect()
}

/// Debug diagnostics on where the reads at a locus come from, one `key=value` line per
/// locus so a whole run can be tallied: how many are secondary or supplementary alignments,
/// whether those carry HP tags and from which phase set, how many supplementary pieces belong
/// to a read whose primary alignment is also at the locus (one molecule counted twice), and
/// how many (with `--mode fast`) yield an allele sequence. `tagged_other_ps` counts the
/// primary reads whose HP tag is dropped because it belongs to another phase set.
fn log_read_origins<'a>(
    records: impl Iterator<Item = &'a bam::Record> + Clone,
    repeat: &crate::repeats::RepeatInterval,
    main_ps: Option<u32>,
    sliced: bool,
    fast_flank: u32,
) {
    let other_ps = |record: &bam::Record| {
        matches!(parse_bam::get_phase(record), 1 | 2)
            && parse_bam::get_phase_set(record).is_some_and(|ps| Some(ps) != main_ps)
    };
    let primary_ids: std::collections::HashSet<u64> = records
        .clone()
        .filter(|r| !r.is_secondary() && !r.is_supplementary())
        .filter_map(|r| parse_bam::molecule_id(r, &repeat.chrom))
        .collect();
    let (mut total, mut secondary, mut tagged_other_ps) = (0, 0, 0);
    let (mut supp, mut supp_tagged, mut supp_other_ps, mut supp_with_primary, mut supp_allele) =
        (0, 0, 0, 0, 0);
    for record in records {
        total += 1;
        if record.is_secondary() {
            secondary += 1;
        } else if record.is_supplementary() {
            supp += 1;
            supp_tagged += usize::from(matches!(parse_bam::get_phase(record), 1 | 2));
            supp_other_ps += usize::from(other_ps(record));
            supp_with_primary += usize::from(
                parse_bam::molecule_id(record, &repeat.chrom)
                    .is_some_and(|id| primary_ids.contains(&id)),
            );
            if sliced {
                supp_allele += usize::from(
                    parse_bam::repeat_sequence_from_alignment(
                        record,
                        repeat.start,
                        repeat.end,
                        fast_flank,
                    )
                    .is_some(),
                );
            }
        } else {
            tagged_other_ps += usize::from(other_ps(record));
        }
    }
    debug!(
        "{repeat}: read origins: reads={total} secondary={secondary} supplementary={supp} \
         supplementary_tagged={supp_tagged} supplementary_other_ps={supp_other_ps} \
         supplementary_with_primary={supp_with_primary} supplementary_allele={supp_allele} \
         tagged_other_ps={tagged_other_ps} main_ps={}",
        main_ps.map_or("none".to_string(), |ps| ps.to_string())
    );
}

/// Whether the sliced reads still support a call, i.e. whether `--mode fast` can be used
/// here. Reads that do not span the locus were dropped, which may leave a haplotype short;
/// the locus then goes to the alignment path, which can still use those reads.
///
/// The bar is what genotyping will actually need: `--support` reads for the one haplotype
/// of a haploid chromosome, `--support` per haplotype when the input is already phased, and
/// twice that when unphased reads still have to be split into two haplotypes. A phased locus
/// whose HP tags cannot give each haplotype `--support` reads even before slicing (untagged
/// reads, tags from another phase set) will be split like unphased reads whichever path it
/// takes, so it gets the unphased bar; re-aligning cannot add tags.
fn enough_support(
    reads: &parse_bam::Reads,
    repeat: &crate::repeats::RepeatInterval,
    args: &Cli,
) -> bool {
    let pooled = reads.phase0.len() + reads.phase1.len() + reads.phase2.len();
    if crate::vcf::chrom_is_haploid(args, &repeat.chrom) {
        reads.phase0.len() >= args.support
    } else if args.is_unphased() {
        pooled >= 2 * args.support
    } else if reads.tagged[1] >= args.support && reads.tagged[2] >= args.support {
        reads.phase1.len() >= args.support && reads.phase2.len() >= args.support
    } else {
        pooled >= 2 * args.support
    }
}

pub fn genotype_repeats(args: Cli) {
    debug!("Genotyping STRs in {}", args.bam);
    check_files_exist(&args);
    let repeats = get_targets(&args);
    crate::vcf::write_vcf_header(&args, repeats.source.as_deref());
    let stdout = io::stdout(); // get the global stdout entity
    let mut handle = io::BufWriter::new(stdout); // wrap that handle in a buffer

    // Setup progress bar with smoothed ETA
    let num_intervals = repeats.num_intervals;
    let pb = ProgressBar::new(num_intervals as u64);
    pb.set_style(
        ProgressStyle::default_bar()
            .template("{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {pos}/{len} loci ({eta})")
            .expect("Failed to set progress bar template")
    );
    // Enable steady tick for smoothed ETA calculation (updates every 100ms)
    pb.enable_steady_tick(std::time::Duration::from_millis(100));

    // Convert iterator to vector for batching
    let repeats_vec = repeats.into_vec();

    // Create batches of nearby targets (10KB default threshold)
    let batch_distance_threshold = 10000; // 10KB - targets within this distance are grouped
    let batches = create_batches(repeats_vec, batch_distance_threshold);

    info!("Processing {} targets in {} batches", num_intervals, batches.len());

    // Built for every thread count, 1 included: the per-locus code has rayon parallelism of its
    // own (the distance matrix in phase_insertions), which otherwise runs on rayon's default
    // global pool of one thread per core, so `--unphased -t 1` used every core.
    rayon::ThreadPoolBuilder::new()
        .num_threads(args.threads)
        .build_global()
        .expect("Failed to create threadpool");

    if args.threads == 1 {
        // When running single threaded things become easier and the tool will require less memory
        // Output is returned in the same order as the bed, and therefore not sorted before writing immediately to stdout
        // The indexedreader is created once and passed on to the function
        let mut bam = parse_bam::create_bam_reader(&args.bam, &args.fasta);
        for batch in &batches {
            let records = genotype_batch(batch, &mut bam, &args, || {
                parse_bam::create_bam_reader(&args.bam, &args.fasta)
            });
            for record in records {
                writeln!(handle, "{record}").expect("Failed writing the result.");
            }
            // every locus counts, written or failed
            pb.inc(batch.repeats.len() as u64);
        }
    } else if args.sorted {
        // output is sorted by chrom, start and end

        // Batches are handed out strictly in output order (chromosomes in human order, then
        // position) through a shared counter, and a writer thread emits each batch as soon as
        // all earlier ones are written. At most about one batch per thread is held back, so
        // memory does not grow with the catalog, unlike collecting every record and sorting.
        // (rayon's par_iter hands each thread a contiguous slice instead, which would leave
        // most of the output waiting on the first slice.)
        let reader_pool = BamReaderPool::new(args.bam.clone(), args.fasta.clone());

        let mut ordered: Vec<&Batch> = batches.iter().collect();
        ordered.sort_by(|a, b| {
            human_compare(&a.chromosome, &b.chromosome).then(a.start.cmp(&b.start))
        });

        let next_batch = AtomicUsize::new(0);
        let handle = &mut handle;

        std::thread::scope(|scope| {
            // created inside the scope so that `tx` is dropped when a worker panics: the writer
            // then ends, the scope joins it and the panic propagates, rather than a hang
            let (tx, rx) = mpsc::channel::<(usize, Vec<crate::vcf::VCFRecord>)>();
            let writer = scope.spawn(move || {
                let mut waiting: BTreeMap<usize, Vec<crate::vcf::VCFRecord>> = BTreeMap::new();
                let mut next_to_write = 0;
                for (index, records) in rx {
                    waiting.insert(index, records);
                    while let Some(mut records) = waiting.remove(&next_to_write) {
                        // already in order; the sort is a guard and ties stay put
                        records.sort();
                        for record in records {
                            writeln!(handle, "{record}").expect("Failed writing the result.");
                        }
                        next_to_write += 1;
                    }
                }
            });

            // one worker loop per pool thread
            rayon::broadcast(|_| {
                loop {
                    let index = next_batch.fetch_add(1, Ordering::Relaxed);
                    let Some(batch) = ordered.get(index) else {
                        break;
                    };
                    let records = reader_pool.with_reader(|reader| {
                        genotype_batch(batch, reader, &args, || reader_pool.new_reader())
                    });
                    pb.inc(batch.repeats.len() as u64);
                    // an empty batch is still sent: the writer waits for every index
                    tx.send((index, records))
                        .expect("Output writer stopped early");
                }
            });

            drop(tx); // closes the channel, so the writer finishes
            writer.join().expect("Output writer panicked");
        });
    } else {
        // run in parallel, but output is most probably unsorted
        // par_bridge does not guarantee that results are returned in order
        // but writing it out immediately makes for low memory usage
        // this does not use the BufWriter (as that doesn't work across threads), but writes directly to stdout

        // Create BAM reader pool for parallel processing
        let reader_pool = BamReaderPool::new(args.bam.clone(), args.fasta.clone());

        batches.par_iter().for_each(|batch| {
            // Get thread-local BAM reader from pool
            let records = reader_pool.with_reader(|reader| {
                genotype_batch(batch, reader, &args, || reader_pool.new_reader())
            });
            for record in records {
                println!("{record}");
            }
            pb.inc(batch.repeats.len() as u64);
        });
    }
    pb.finish_and_clear();
    handle.flush().expect("Failed writing the result.");
    let failed = FAILED_LOCI.load(Ordering::Relaxed);
    if failed > 0 {
        eprintln!(
            "ERROR: {failed} of {num_intervals} loci could not be genotyped and are missing from \
             the VCF (see the errors above). The VCF is incomplete."
        );
        std::process::exit(1);
    }
}

fn get_targets(args: &Cli) -> RepeatIntervalIterator {
    let repeats = match (&args.region, &args.region_file, args.pathogenic) {
        // a region string
        (Some(region), None, false) => RepeatIntervalIterator::from_string(region, &args.fasta),
        // a region file
        (None, Some(region_file), false) => {
            RepeatIntervalIterator::from_bed(region_file, &args.fasta)
        }
        // with --pathogenic
        (None, None, true) => RepeatIntervalIterator::pathogenic(&args.fasta),
        // invalid input
        _ => {
            eprintln!("ERROR: Specify a region string (-r), a region_file (-R) or --pathogenic!\n");
            std::process::exit(1);
        }
    };

    // Filter by max_locus size if specified
    if let Some(max_size) = args.max_locus {
        repeats.filter_by_size(max_size)
    } else {
        repeats
    }
}

#[test]
fn untagged_reads_are_extracted_only_when_they_look_long() {
    // haplotype medians 20 and 40 bp: the screen passes untagged reads above 60 bp
    let mut tagged: [Vec<usize>; 3] = [vec![], vec![18, 20, 22], vec![40, 40, 41]];
    let phase0 = vec![b"a".to_vec(), b"b".to_vec(), b"c".to_vec()];
    let untagged = [(0, 40), (1, 61), (2, 400)];
    assert_eq!(
        long_untagged(&mut tagged, &untagged, &phase0),
        vec![b"b".to_vec(), b"c".to_vec()]
    );
    // no spanning tagged read to compare with: every spanning untagged read qualifies
    let mut none: [Vec<usize>; 3] = Default::default();
    assert_eq!(long_untagged(&mut none, &untagged, &phase0).len(), 3);
}

#[test]
fn a_batch_is_retried_until_it_succeeds() {
    let mut calls = 0;
    let result = with_retries(3, std::time::Duration::ZERO, "test", |tried| {
        calls += 1;
        assert_eq!(tried, calls - 1, "each attempt is told how many failed before it");
        if calls < 3 {
            Err(format!("failure {calls}"))
        } else {
            Ok(calls)
        }
    });
    assert_eq!(result, Ok(3));
}

#[test]
fn a_batch_that_keeps_failing_gives_up_with_the_last_error() {
    let mut calls = 0;
    let result: Result<(), String> = with_retries(3, std::time::Duration::ZERO, "test", |_| {
        calls += 1;
        Err(format!("failure {calls}"))
    });
    assert_eq!(calls, 4, "one attempt and three retries");
    assert_eq!(result, Err("failure 4".to_string()));
}
