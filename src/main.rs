#![allow(non_snake_case)]
use clap::parser::ValueSource;
use clap::{CommandFactory, FromArgMatches, Parser, ValueEnum};
use log::{info, warn};
use std::path::PathBuf;

pub mod bam_pool;
pub mod batching;
pub mod call;
pub mod consensus;
pub mod dbscan;
pub mod features;
pub mod genotype;
pub mod motif;
pub mod parse_bam;
pub mod phase_insertions;
pub mod repeats;
pub mod sex;
pub mod untagged;
pub mod utils;
pub mod vcf;

/// How the repeat sequence of a read is recovered.
#[derive(ValueEnum, Clone, Copy, Debug, PartialEq, Eq)]
pub enum GenotypingMode {
    /// Re-align every read to a reference with the repeat excised and take the sequence
    /// that fails to align. Slow, but recovers alleles from reads that the original
    /// alignment clipped or placed badly, which is what large expansions look like.
    Sensitive,
    /// Cut the repeat straight out of the CIGAR of the alignment in the BAM/CRAM. Orders
    /// of magnitude faster, but only reads that span the locus can contribute; loci left
    /// without enough spanning reads fall back to `sensitive`.
    Fast,
}

/// Strategy for splitting unphased reads into haplotypes.
#[derive(ValueEnum, Clone, Copy, Debug, PartialEq, Eq)]
pub enum PhasingStrategy {
    /// Length-weighted Levenshtein distance + Ward hierarchical clustering.
    Ward,
    /// k-mer composition feature vectors + DBSCAN.
    Dbscan,
    /// QC mode: report the Ward call but additionally run DBSCAN and flag substantial
    /// length discordance (DISCORDANT_LENGTH / DBSCAN_RB) for review.
    Both,
}

/// What to optimise when deciding whether an allele counts as reference.
#[derive(clap::ValueEnum, Clone, Copy, Debug, PartialEq, Eq)]
pub enum Priority {
    /// Prioritise finding expanded alleles over resolving small ones. Loci whose reads all
    /// look near-reference are reported as reference without being genotyped, which is
    /// faster and costs resolution below ~3 bases. Long expansions are unaffected.
    Expanded,
    /// Report a variant unless the allele matches the reference exactly, so SNVs and
    /// interruptions inside the repeat are reported too. The default.
    Sensitive,
    /// Report an allele within 2% of the reference length as reference (the default before
    /// v1.6.0). Absorbs small consensus errors, but also real SNVs in longer repeats.
    Balanced,
    /// Require a clear difference before reporting a variant. Highest precision.
    Precise,
}

// The arguments end up in the Cli struct
#[derive(Parser, Debug)]
#[command(author, version, about = "Tool to genotype STRs from long reads", long_about = None)]
pub struct Cli {
    /// reference genome
    #[arg(value_parser = is_file)]
    fasta: String,

    /// BAM or CRAM file to call STRs in
    #[arg(value_parser = is_file)]
    bam: String,

    /// Region string to genotype expansion in (format: chr:start-end)
    #[arg(short, long)]
    region: Option<String>,

    /// Bed file with region(s) to genotype expansion(s) in  
    #[arg(short = 'R', long, value_parser = is_file)]
    region_file: Option<String>,

    /// Genotype the pathogenic STRs from STRchive
    #[arg(long, default_value_t = false)]
    pathogenic: bool,

    /// Minimal length of an insertion at the repeat junction for it to count towards the
    /// allele (inclusive). Insertions shorter than this are read noise far more often than
    /// sequence: dropping to 1 in 02d9540 cost about 11 points of allele-length concordance
    /// against the GIAB HG002 truth set, and restoring a threshold recovers it. Only used
    /// with --mode sensitive
    #[arg(short, long, default_value_t = 4)]
    minlen: usize,

    /// minimal number of supporting reads per haplotype
    #[arg(short, long, default_value_t = 3)]
    support: usize,

    // ---------------------------------------------------------------------------------
    // Tuning knobs, hidden from --help on purpose. They exist so the benchmark can sweep a
    // parameter without a rebuild, which is what makes runs comparable by content rather
    // than by which branch someone had checked out. They are NOT a stable interface: once
    // the measurements settle, the winning value becomes the default and the flag goes.
    // Do not document these in the README and do not rely on them in scripts.
    // ---------------------------------------------------------------------------------
    // Sensitive-path only in practice: parse_cs is reached through find_insertions, so with
    // --mode fast this touches nothing except the clipped-read fallback - measured at 15
    // loci in 50,000 (0.03%), with every headline metric identical. In sensitive mode
    // narrowing it to 10 was worth about +0.5 on top of the other defaults, which is not
    // enough to justify a user-facing flag on a non-default path. Kept hidden because it
    // is the only handle on how much stray flank sequence parse_cs folds in, which is one
    // half of issue #24.
    //
    // NOTE an off-by-one that matters if this is ever narrowed further: the left flank of
    // the repeat-compressed reference is `flanking + 1` bases and the right is
    // `flanking - 1`, so the junction sits at offset flanking+1 while the window below is
    // centred on `flanking`. At +/-30 that is harmless; at 0 it excludes the junction
    // entirely and every locus no-calls.
    /// How far from the repeat/flank junction an insertion may sit and still be folded
    /// into the allele, in the sensitive path. Wider tolerates an aligner that places the
    /// insertion off the annotated boundary; narrower folds in less stray flank sequence
    #[arg(long, default_value_t = 30, hide = true)]
    junction_window: i32,

    /// What to prioritise when deciding whether an allele counts as reference.
    ///
    /// 'sensitive', 'balanced' and 'precise' change only the emitted genotype (GT): the
    /// measured allele lengths in RB, FRB and MRL are byte-identical under all three, so if
    /// you work from the lengths rather than the genotype they change nothing for you.
    ///
    /// 'expanded' is different in kind. It reports a locus as reference *without genotyping
    /// it* when every read looks near-reference: RB and MRL are 0 there, which is a real
    /// finding (every read matched the reference length) rather than a placeholder, but SUP
    /// and SC are '.' because no consensus was built. Faster, and it gives up resolution
    /// below ~3 bases; long expansions are unaffected
    #[arg(long, value_enum, default_value_t = Priority::Sensitive)]
    priority: Priority,

    // The three --ref-* knobs below are how --priority's three settings were derived, and
    // are kept hidden rather than deleted so the mapping can be re-derived if the consensus
    // changes again. Measured on 10,000 loci, fast + trim 0.35, recall/precision/F1 at
    // truth-variant loci:
    //     max_edits 0            99.0 / 54.2 / 70.1   -> priority sensitive
    //     divisor 50 (2% of REF) 85.5 / 58.7 / 69.6   -> priority balanced
    //     divisor 20, inclusive  39.9 / 91.8 / 55.7   -> priority precise
    //     divisor 20, strict     52.1 / 83.0 / 64.0   <- the old default, on no frontier
    // That truth judged genotypes by length only, so a real SNV inside a repeat counted as a
    // false positive. Against the sequence-resolved T2T truth (HG002 stage B, phased, 42,402
    // loci, v1.6.0) max_edits 0 is clearly better: exact sequence 91.9% -> 95.8% (96.6%
    // without the 1|1 merge), with 33 hom-ref loci gaining a false variant against 1,715
    // fixed, and lengths unchanged. Hence the default moved from balanced to sensitive.
    // Note `inclusive` LOOSENS the rule (more alleles called reference), which is the
    // opposite of what the name suggests on first reading.
    /// Fixed edit distance an allele may differ from the reference and still be reported
    /// as reference. Negative defers to --priority
    #[arg(long, default_value_t = -1, hide = true, allow_hyphen_values = true)]
    ref_max_edits: i32,

    /// Divisor for the length-scaled reference-similarity threshold (20 = 5% of REF).
    /// 0 defers to --priority
    #[arg(long, default_value_t = 0, hide = true)]
    ref_edit_divisor: usize,

    /// Compare the edit distance with <= rather than <, so the stated tolerance is the
    /// real one rather than one edit tighter
    #[arg(long, default_value_t = false, hide = true)]
    ref_edit_inclusive: bool,

    /// Seed the POA graph with the read closest to the cluster median length instead of
    /// the first sampled read, whose indels would otherwise become the graph's backbone
    #[arg(long, default_value_t = true, hide = true)]
    poa_medoid_seed: bool,

    // 0.35 is the optimum of a six-point ladder (0.10/0.20/0.35/0.40/0.45/0.50) on 10,000
    // loci; it turns over on both sides, and above it the -1 bin grows, which is real
    // sequence being cut rather than one-read overhangs. The fraction maps to
    // ceil(fraction * n_reads), so its effective value is an integer that shifts with
    // depth - an absolute read count would be a cleaner parameterisation if this is ever
    // revisited.
    /// Fraction of a cluster's reads that must support an edge for the consensus to run
    /// through it at either end. Guards against the consensus walking out along a
    /// single read's overhang. 0 disables trimming
    #[arg(long, default_value_t = 0.35, hide = true)]
    poa_trim_fraction: f64,

    // 3/2 and 8/6 tied on 10,000 truth-set loci (within 0.1 point), both ahead of 14/27, the
    // old rust-bio scoring converted to costs; 3/2 was marginally better on long expansions.
    /// POA mismatch cost (poasta, linear gap model)
    #[arg(long, default_value_t = 3, hide = true)]
    poa_mismatch: u8,

    /// POA cost per gap base (poasta, linear gap model)
    #[arg(long, default_value_t = 2, hide = true)]
    poa_gap: u8,

    // median-length against poasta's own tie-break, on seeds held out from tuning: +1.2 to
    // +3.3 points exact and +0.4 to +0.7 within 1 bp over rust-bio's POA, where plain poasta
    // lost 0.6-0.9 points within 1 bp to alleles running long in homopolymers.
    /// How the POA consensus resolves equally heavy edges
    #[arg(long, value_enum, default_value_t = consensus::PoaTies::MedianLength, hide = true)]
    poa_ties: consensus::PoaTies,

    // On HG002 stage B (fd7ff08, rescored from MRL): exact 96.61 -> 97.15 phased (+290 calls
    // made exact, -62), STR 85.69 -> 87.81, VNTR 98.41 -> 98.69; unphased 92.70 -> 93.08.
    /// Don't report two alleles that differ only in their consensus as homozygous
    #[arg(long, default_value_t = false, hide = true)]
    no_homozygous_snap: bool,

    // Before v1.6.0 two non-reference alleles within 5% edit distance were reported as 1|1
    // with the first allele's sequence only, dropping a real SNV (or a few bases of length)
    // from the second; on HG002 stage B turning that off took exact sequence 95.8 -> 96.6.
    /// Report two non-reference alleles within 5% edit distance of each other as one (1|1),
    /// as before v1.6.0, instead of only identical ones
    #[arg(long, default_value_t = false, hide = true)]
    merge_similar_alleles: bool,

    /// Drop reads whose length is outside mean +/- this many standard deviations before the
    /// consensus (#36)
    #[arg(long, default_value_t = 2.0, hide = true)]
    outlier_std_factor: f64,

    // 2 against the old 5, on 10,000 held-out random loci (seed 11): exact +0.3 (paired z 2.5),
    // within 1 bp +0.5 (z 4.1), no change in no-calls, neutral on 5,072 long expansions.
    // Switching removal off, or trimming at 1 or 3 std devs instead of 2, was worse. Errors at
    // long loci lean long (924 vs 785 alleles), so the filter helps by dropping stray long
    // reads rather than biasing expansions short as #36 suspected.
    /// DBSCAN neighbourhood radius for --unphased dbscan (#32)
    #[arg(long, default_value_t = phase_insertions::DBSCAN_EPS, hide = true)]
    dbscan_eps: f64,

    /// Weight of the normalised length axis against k-mer composition for --unphased dbscan (#32)
    #[arg(long, default_value_t = phase_insertions::DBSCAN_LENGTH_WEIGHT, hide = true)]
    dbscan_length_weight: f64,

    /// Only drop length outliers when the cluster's (floored) standard deviation is at least
    /// this; a value above any real spread disables outlier removal (#36)
    #[arg(long, default_value_t = 2, hide = true)]
    outlier_min_std: usize,

    /// Minimum mapping quality of a read to be used. Lower it (down to 0) to keep
    /// ambiguously mapped reads, which matters in segmental duplications
    #[arg(long, default_value_t = 10)]
    mapq: u8,

    /// Number of parallel threads to use
    #[arg(short, long, default_value_t = 1)]
    threads: usize,

    /// Sample name to use in VCF header, if not provided, the bam file name is used
    #[arg(long)]
    sample: Option<String>,

    /// Print information on somatic variability
    #[arg(long, default_value_t = false)]
    somatic: bool,

    /// Reads are not phased: split them into haplotypes with the given strategy.
    /// 'ward': length-weighted Levenshtein with hierarchical clustering — the general
    /// choice, and the one to use when alleles differ mainly in length.
    /// 'dbscan': k-mer composition — separates alleles that differ in motif composition
    /// rather than in length, which Ward's length-weighted distance tends to merge.
    /// 'both': run Ward and additionally DBSCAN, reporting the Ward call but flagging
    /// substantial length discordance (DISCORDANT_LENGTH / DBSCAN_RB) — a QC mode for
    /// complicated regions where neither strategy should be trusted silently.
    ///
    /// A value is required: the strategies suit different situations and the right one is
    /// a property of the locus, not a default worth hiding.
    #[arg(long, value_name = "STRATEGY", value_enum)]
    unphased: Option<PhasingStrategy>,

    /// No effect since v1.7.0, kept so existing commands keep working: the reads behind
    /// EXPANSION_OUTLIER are now always reported in OUTLIERS, phased runs included
    #[arg(long, default_value_t = false, hide = true)]
    find_outliers: bool,

    /// The sample's share of reads without an HP tag, measured before genotyping a phased run
    /// (see untagged.rs); not a command-line option
    #[arg(skip = untagged::DEFAULT_BASELINE)]
    untagged_baseline: f64,

    /// Minimum fraction of reads required for a cluster to be considered a haplotype (only with --unphased)
    #[arg(long, default_value_t = 0.1)]
    min_haplotype_fraction: f32,

    /// comma-separated list of haploid (sex) chromosomes, or 'infer' to decide from the
    /// depth of chrX and chrY relative to the autosomes (takes seconds)
    #[arg(long)]
    haploid: Option<String>,

    /// Debug mode
    #[arg(long, default_value_t = false)]
    debug: bool,

    /// Sort output by chrom, start and end
    #[arg(long, default_value_t = false)]
    sorted: bool,

    /// Max number of reads to use to generate consensus alt sequence
    #[arg(long, default_value_t = 20)]
    consensus_reads: usize,

    /// Max number of reads to extract per locus from the bam file for genotyping (use -1 for all reads)
    #[arg(long, default_value_t = 60, allow_hyphen_values = true)]
    max_number_reads: isize,

    /// Maximum locus size to consider (intervals larger than this will be filtered out)
    #[arg(long)]
    max_locus: Option<u32>,

    /// Always use full alignment (disable fast reference check via CIGAR)
    #[arg(long, default_value_t = false)]
    alignment_all: bool,

    /// How to recover the repeat sequence from a read.
    /// 'fast': cut the repeat straight out of the alignment already in the BAM/CRAM
    /// (default).
    /// 'sensitive': re-align every read to a repeat-compressed reference.
    ///
    /// 'fast' is both quicker and more accurate against the GIAB HG002 truth set, including
    /// at long expansions, which was the case it was expected to lose: re-aligning
    /// reconstructs each read's allele by concatenating insertions near the junction, which
    /// folds in stray flanking sequence and cannot subtract deletions, while cutting from
    /// the alignment derives the allele from a reference span and gets both for free.
    #[arg(long, value_name = "MODE", value_enum, default_value_t = GenotypingMode::Fast)]
    mode: GenotypingMode,

    /// How far outside the annotated interval an insertion may sit and still count towards
    /// the allele with --mode fast. Aligners place a large insertion inconsistently, often
    /// tens of bases off the repeat; the default mirrors the tolerance of the sensitive path
    #[arg(long, default_value_t = 20)]
    fast_flank: u32,
}

impl Cli {
    /// Whether the repeat sequence is cut out of the existing alignment rather than
    /// recovered by re-aligning the read.
    pub fn is_fast_mode(&self) -> bool {
        self.mode == GenotypingMode::Fast
    }
}

impl Cli {
    /// Net CIGAR length difference a read may show and still count as reference-like in the
    /// fast reference check (QUICKREF).
    ///
    /// Only `--priority expanded` loosens this. Measured on 50,000 loci: a tolerance of 3
    /// fires on 18,078 loci instead of 2,059 and cuts CPU by 15%, while *improving* exact
    /// concordance by 0.9 points and F1 by 2.5 - because a locus QUICKREF answers is one
    /// full genotyping does not get to answer wrongly. The cost is confined to the strata
    /// it should be: 1-10bp falls 57.4% -> 52.0% and 51-200bp 78.9% -> 73.3%, with long
    /// expansions untouched. Unlike the other three settings this changes *which loci are
    /// genotyped*, not just how the result is labelled.
    pub fn quickref_tolerance(&self) -> i64 {
        match self.priority {
            Priority::Expanded => 3,
            _ => 0,
        }
    }

    /// Whether reads must be split into haplotypes by clustering.
    pub fn is_unphased(&self) -> bool {
        self.unphased.is_some()
    }

    /// The clustering strategy, meaningful only when [`Cli::is_unphased`] is true.
    pub fn phasing_strategy(&self) -> PhasingStrategy {
        self.unphased.unwrap_or(PhasingStrategy::Ward)
    }
}

fn is_file(pathname: &str) -> Result<String, String> {
    if pathname.starts_with("http")
        || pathname.starts_with("https://")
        || pathname.starts_with("s3")
    {
        return Ok(pathname.to_string());
    }

    let path = PathBuf::from(pathname);
    if path.is_file() {
        Ok(pathname.to_string())
    } else {
        Err(format!("Input file {} is invalid", path.display()))
    }
}

// jemalloc as the global allocator (see the jemalloc feature in Cargo.toml). Memory allocated
// by C libraries must still be freed by them, and vice versa: with two allocators in play, a
// buffer handed across (as rust-htslib's faidx once did) crashes.
#[cfg(all(feature = "jemalloc", not(target_env = "msvc")))]
#[global_allocator]
static GLOBAL: tikv_jemallocator::Jemalloc = tikv_jemallocator::Jemalloc;

fn main() {
    env_logger::init();
    let matches = Cli::command().get_matches();
    let mut args = Cli::from_arg_matches(&matches).unwrap_or_else(|e| e.exit());
    if args.haploid.as_deref() == Some("infer") {
        utils::check_files_exist(&args);
        args.haploid = sex::infer_haploid(&args.bam, &args.fasta);
    }
    if !args.is_unphased() {
        utils::check_files_exist(&args);
        args.untagged_baseline = untagged::untagged_baseline(&args.bam, &args.fasta, args.mapq);
    }
    if args.find_outliers {
        warn!(
            "--find-outliers is deprecated and has no effect: since v1.7.0 the reads behind \
             EXPANSION_OUTLIER are always reported in OUTLIERS, in phased runs as well"
        );
    }
    if args.haploid.is_some() {
        warn!(
            "As of v0.20.0, genotypes on --haploid chromosomes are reported as a single allele \
             value (e.g. GT '1', or '.' when missing) per the VCF specification, instead of the \
             previous diploid representation ('1/1', './.'). Per-allele FORMAT/INFO fields (RB, \
             FRB, MRL, SUP, SC, STDEV) likewise carry a single value at these loci. Downstream \
             tools that assumed diploid genotypes may need updating."
        );
    }
    if args.is_fast_mode() && matches.value_source("minlen") == Some(ValueSource::CommandLine) {
        warn!(
            "--minlen has no effect with --mode fast: the allele is read off the alignment \
             rather than collected from insertion operations, so there is no indel length to \
             filter on."
        );
    }
    info!("Collected arguments: {args:?}");
    call::genotype_repeats(args);
}

#[cfg(test)]
#[ctor::ctor(unsafe)]
fn init() {
    env_logger::init();
}

#[test]
fn verify_app() {
    use clap::CommandFactory;
    Cli::command().debug_assert()
}

#[test]
fn defaults_report_every_difference_from_the_reference() {
    use clap::Parser;
    let args = Cli::parse_from([
        "STRdust",
        "test_data/chr7.fa.gz",
        "test_data/small-test-phased.bam",
        "-r",
        "chr7:100-200",
    ]);
    assert_eq!(args.priority, Priority::Sensitive);
    assert!(!args.merge_similar_alleles);
}
