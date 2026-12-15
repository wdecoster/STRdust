use crate::Cli;
use crate::consensus::Consensus;
use crate::utils::{human_compare, levenshtein};
use log::debug;
use rust_htslib::faidx;
use std::cmp::Ordering;
use std::fmt;
use std::io::Read;

pub struct Allele {
    pub length: String, // length of the consensus sequence minus the length of the repeat sequence
    pub full_length: String, // length of the consensus sequence
    pub median_length: String, // median read length of the cluster, relative to the reference
    pub support: String, // number of reads supporting the allele
    pub std_dev: String, // standard deviation of the repeat length
    pub score: String,  // consensus score in the poa graph
    pub imprecise: bool, // cluster read-length spread exceeds the imprecision threshold
    pub seq: String,    // consensus sequence
}

impl Allele {
    /// `ref_len` is the length of the REF sequence written to the record, i.e. of the
    /// annotated repeat in the reference. Taking it from the sequence itself rather than
    /// recomputing it from the coordinates keeps `RB` and `MRL` consistent with `FRB` and
    /// `REF`: the interval is 1-based inclusive start to BED end, so it spans
    /// `end - start + 1` bases, and deriving `end - start` made both fields one too high.
    pub fn from_consensus(consensus: Consensus, ref_len: usize) -> Allele {
        let ref_len = ref_len as i32;
        match consensus.seq {
            Some(seq) => Allele {
                length: (seq.len() as i32 - ref_len).to_string(),
                full_length: seq.len().to_string(),
                median_length: (consensus.median_length as i32 - ref_len).to_string(),
                support: consensus.support.to_string(),
                std_dev: consensus.std_dev.to_string(),
                score: consensus.score.to_string(),
                imprecise: consensus.imprecise,
                seq,
            },
            None => Allele {
                length: ".".to_string(),
                full_length: ".".to_string(),
                median_length: ".".to_string(),
                support: consensus.support.to_string(),
                std_dev: ".".to_string(),
                score: ".".to_string(),
                imprecise: false,
                seq: ".".to_string(),
            },
        }
    }
}

/// The repeat fields (MOT, LPS, LPSM) of one allele sequence; "." when it holds no repeat.
fn repeat_fields(seq: &str, reference: &str) -> [String; 3] {
    match crate::motif::summarize(seq, reference) {
        Some(s) => [s.motifs, s.lps.to_string(), s.lps_motif],
        None => std::array::from_fn(|_| ".".to_string()),
    }
}

pub struct VCFRecord {
    pub chrom: std::sync::Arc<str>,
    pub start: u32,
    pub id: String, // catalog locus name, or "."
    pub end: u32,
    pub ref_seq: String,
    pub alt_seq: Option<String>,
    pub length: (String, String),
    pub full_length: (String, String),
    pub median_length: (String, String),
    pub support: (String, String),
    pub std_dev: (String, String),
    pub score: (String, String),
    pub motif: (String, String), // repeat units per allele, dominant first, see motif::allele_motifs
    pub lps: (String, String),   // longest pure segment per allele in bases, see motif::summarize
    pub lps_motif: (String, String), // the unit of that segment
    pub somatic_info_field: String,
    pub outliers: String,
    pub n_clusters: String,
    pub dbscan_rb: String,
    pub time_taken: String,
    pub ps: Option<u32>, // phase set identifier
    pub flags: String,
    pub allele: (String, String),
    pub haploid: bool, // locus on a --haploid chromosome: report a single allele value (e.g. "1", not "1|1")
}

/// A chromosome listed (comma-separated) under `--haploid` is treated as haploid, so
/// genotypes at its loci are reported as a single allele value per the VCF specification.
pub fn chrom_is_haploid(args: &Cli, chrom: &str) -> bool {
    args.haploid
        .as_ref()
        .is_some_and(|h| h.split(',').any(|c| c == chrom))
}

impl VCFRecord {
    pub fn new(
        mut consenses: Vec<Consensus>,
        repeat_ref_sequence: String,
        all_insertions: Option<Vec<String>>,
        outlier_insertions: Option<Vec<String>>,
        n_clusters: Option<usize>,
        dbscan_rb: Option<String>,
        repeat: &crate::repeats::RepeatInterval,
        ps: Option<u32>,
        mut flag: Vec<String>,
        args: &Cli,
    ) -> VCFRecord {
        let haploid = chrom_is_haploid(args, &repeat.chrom);

        // On a haploid chromosome a single consensus is built, so the record carries one
        // allele; otherwise two consensus sequences are popped (in reverse, due to .pop()).
        let (allele1, allele2) = if haploid {
            let allele1 = Allele::from_consensus(
                consenses
                    .pop()
                    .expect("Failed getting allele1 from consenses"),
                repeat_ref_sequence.len(),
            );
            (allele1, None)
        } else {
            let allele2 = Allele::from_consensus(
                consenses
                    .pop()
                    .expect("Failed getting allele2 from consenses"),
                repeat_ref_sequence.len(),
            );
            let allele1 = Allele::from_consensus(
                consenses
                    .pop()
                    .expect("Failed getting allele1 from consenses"),
                repeat_ref_sequence.len(),
            );
            (allele1, Some(allele2))
        };

        let (genotype1, genotype2) = match &allele2 {
            Some(allele2) => {
                debug!(
                    "Genotyping {repeat}:{repeat_ref_sequence} with {} and {}",
                    allele1.seq, allele2.seq,
                );
                let gts = determine_genotypes(
                    &repeat_ref_sequence,
                    &allele1.seq,
                    &allele2.seq,
                    similarity_rule(args),
                    args.merge_similar_alleles,
                );
                debug!(
                    "Genotype result for {repeat}: {}|{} (ref len: {}, allele1 len: {}, allele2 len: {})",
                    gts.0,
                    gts.1,
                    repeat_ref_sequence.len(),
                    allele1.seq.len(),
                    allele2.seq.len()
                );
                gts
            }
            None => {
                debug!("Genotyping haploid {repeat}:{repeat_ref_sequence} with {}", allele1.seq);
                let gt = determine_haploid_genotype(
                    &repeat_ref_sequence,
                    &allele1.seq,
                    similarity_rule(args),
                );
                debug!("Haploid genotype result for {repeat}: {gt}");
                // The second slot is unused for haploid records (not emitted by Display).
                (gt, ".".to_string())
            }
        };

        let alts = match (genotype1.as_str(), genotype2.as_str()) {
            ("1", "0") | ("1", ".") | ("1", "1") => allele1.seq.clone(), // if both alleles are the same, only report one
            ("0", "1") | (".", "1") => allele2.as_ref().unwrap().seq.clone(),
            ("1", "2") => allele1.seq.clone() + "," + &allele2.as_ref().unwrap().seq,
            _ => ".".to_string(), // includes ./. and 0/0, and haploid 0 / .
        };

        let somatic_info_field = match all_insertions {
            Some(somatic_insertions) => {
                format!(";SEQS={}", somatic_insertions.join(","))
            }
            None => "".to_string(),
        };

        let outliers = match outlier_insertions {
            Some(outlier_insertions) => {
                if outlier_insertions.is_empty() {
                    "".to_string()
                } else {
                    format!(";OUTLIERS={}", outlier_insertions.join(","))
                }
            }
            None => "".to_string(),
        };

        let n_clusters = match n_clusters {
            Some(n) => format!(";NCLUSTERS={n}"),
            None => "".to_string(),
        };

        let dbscan_rb = match dbscan_rb {
            Some(rb) => format!(";DBSCAN_RB={rb}"),
            None => "".to_string(),
        };

        // Flag the locus when either called allele's cluster has a wide read-length spread:
        // a single consensus length is then not representative (e.g. continuous/long-tailed loci).
        let allele2_imprecise = allele2.as_ref().map(|a| a.imprecise).unwrap_or(false);
        if (allele1.imprecise || allele2_imprecise) && !flag.iter().any(|f| f == "IMPRECISE_LENGTH")
        {
            flag.push("IMPRECISE_LENGTH".to_string());
        }
        let flags = if flag.is_empty() {
            "".to_string()
        } else {
            format!("{};", flag.join(";"))
        };
        let time_taken = repeat.time_field(args.debug);
        // The second slot of each FORMAT field holds the value of the second allele for diploid
        // records; for haploid records it stays "." and is not emitted by Display.
        let dot = || ".".to_string();
        let fields1 = repeat_fields(&allele1.seq, &repeat_ref_sequence);
        let fields2 = match &allele2 {
            Some(a) => repeat_fields(&a.seq, &repeat_ref_sequence),
            None => std::array::from_fn(|_| ".".to_string()),
        };
        let [motif, lps, lps_motif] =
            std::array::from_fn(|i| (fields1[i].clone(), fields2[i].clone()));
        VCFRecord {
            chrom: repeat.chrom.clone(),
            id: repeat.id.clone().unwrap_or_else(|| ".".to_string()),
            start: repeat.start,
            end: repeat.end,
            ref_seq: repeat_ref_sequence,
            alt_seq: Some(alts),
            length: (
                allele1.length,
                allele2
                    .as_ref()
                    .map(|a| a.length.clone())
                    .unwrap_or_else(&dot),
            ),
            full_length: (
                allele1.full_length,
                allele2
                    .as_ref()
                    .map(|a| a.full_length.clone())
                    .unwrap_or_else(&dot),
            ),
            median_length: (
                allele1.median_length,
                allele2
                    .as_ref()
                    .map(|a| a.median_length.clone())
                    .unwrap_or_else(&dot),
            ),
            support: (
                allele1.support,
                allele2
                    .as_ref()
                    .map(|a| a.support.clone())
                    .unwrap_or_else(&dot),
            ),
            std_dev: (
                allele1.std_dev,
                allele2
                    .as_ref()
                    .map(|a| a.std_dev.clone())
                    .unwrap_or_else(&dot),
            ),
            motif,
            lps,
            lps_motif,
            score: (
                allele1.score,
                allele2
                    .as_ref()
                    .map(|a| a.score.clone())
                    .unwrap_or_else(&dot),
            ),
            somatic_info_field,
            outliers,
            n_clusters,
            dbscan_rb,
            time_taken,
            ps,
            flags,
            allele: (genotype1.to_string(), genotype2.to_string()),
            haploid,
        }
    }

    pub fn quick_reference(
        repeat: &crate::repeats::RepeatInterval,
        repeat_ref_seq: &str,
        flags: Vec<String>,
        args: &crate::Cli,
    ) -> VCFRecord {
        let time_taken = repeat.time_field(args.debug);
        // every read matched the reference length, so REF is the allele
        let [motif, lps, lps_motif] =
            repeat_fields(repeat_ref_seq, repeat_ref_seq).map(|v| (v.clone(), v));
        let flags_str = if flags.is_empty() {
            "".to_string()
        } else {
            format!("{};", flags.join(";"))
        };
        VCFRecord {
            chrom: repeat.chrom.clone(),
            id: repeat.id.clone().unwrap_or_else(|| ".".to_string()),
            start: repeat.start,
            end: repeat.end,
            ref_seq: repeat_ref_seq.to_string(),
            // "." as the ALT, but through the normal FORMAT rather than a shortened one:
            // QUICKREF established that every read matches the reference length, so RB 0 and
            // FRB = len(REF) are measurements, not placeholders, and dropping them lost real
            // information. A FORMAT that varies between records in one file also breaks any
            // reader that indexes the sample column positionally.
            alt_seq: Some(".".to_string()),
            length: ("0".to_string(), "0".to_string()),
            full_length: (repeat_ref_seq.len().to_string(), repeat_ref_seq.len().to_string()),
            median_length: ("0".to_string(), "0".to_string()),
            support: (".".to_string(), ".".to_string()),
            std_dev: (".".to_string(), ".".to_string()),
            score: (".".to_string(), ".".to_string()),
            motif,
            lps,
            lps_motif,
            somatic_info_field: "".to_string(),
            outliers: "".to_string(),
            n_clusters: "".to_string(),
            dbscan_rb: "".to_string(),
            time_taken,
            ps: None,
            flags: flags_str,
            allele: ("0".to_string(), "0".to_string()),
            haploid: chrom_is_haploid(args, &repeat.chrom),
        }
    }

    pub fn missing_genotype(
        repeat: &crate::repeats::RepeatInterval,
        repeat_ref_seq: &str,
        support: String,
        args: &crate::Cli,
    ) -> VCFRecord {
        let time_taken = repeat.time_field(args.debug);
        VCFRecord {
            chrom: repeat.chrom.clone(),
            id: repeat.id.clone().unwrap_or_else(|| ".".to_string()),
            start: repeat.start,
            end: repeat.end,
            ref_seq: repeat_ref_seq.to_string(),
            alt_seq: Some(".".to_string()),
            length: (".".to_string(), ".".to_string()),
            full_length: (".".to_string(), ".".to_string()),
            median_length: (".".to_string(), ".".to_string()),
            support: (support, ".".to_string()),
            std_dev: (".".to_string(), ".".to_string()),
            score: (".".to_string(), ".".to_string()),
            motif: (".".to_string(), ".".to_string()),
            lps: (".".to_string(), ".".to_string()),
            lps_motif: (".".to_string(), ".".to_string()),
            somatic_info_field: "".to_string(),
            outliers: "".to_string(),
            n_clusters: "".to_string(),
            dbscan_rb: "".to_string(),
            time_taken,
            ps: None,
            flags: "".to_string(),
            allele: (".".to_string(), ".".to_string()),
            haploid: chrom_is_haploid(args, &repeat.chrom),
        }
    }

    pub fn single_read(
        seq: &str,
        repeat: &crate::repeats::RepeatInterval,
        repeat_ref_seq: &str,
        all_insertions: Option<Vec<String>>,
        ps: Option<u32>,
        flag: Vec<String>,
        args: &crate::Cli,
    ) -> VCFRecord {
        let single = repeat_fields(seq, repeat_ref_seq);
        let somatic_info_field = match all_insertions {
            Some(somatic_insertions) => {
                format!(";SEQS={}", somatic_insertions.join(","))
            }
            None => "".to_string(),
        };
        let time_taken = repeat.time_field(args.debug);
        VCFRecord {
            chrom: repeat.chrom.clone(),
            id: repeat.id.clone().unwrap_or_else(|| ".".to_string()),
            start: repeat.start,
            end: repeat.end,
            ref_seq: repeat_ref_seq.to_string(),
            alt_seq: Some(seq.to_string()),
            // RB is measured against the reference sequence actually emitted, which is
            // end - start + 1 bases; `end - start` here was the last survivor of #22 and
            // made every single-read call one base too long. Saturating because a read
            // shorter than the reference is a contraction, not an underflow.
            // signed, like Allele::from_consensus: a read shorter than the reference is a
            // contraction and must report a negative RB. Saturating here reported every
            // single-read contraction as 0 while the ALT was visibly shorter than REF.
            length: ((seq.len() as i32 - repeat_ref_seq.len() as i32).to_string(), ".".to_string()),
            full_length: ((seq.len() as u32).to_string(), ".".to_string()),
            median_length: (
                (seq.len() as i32 - repeat_ref_seq.len() as i32).to_string(),
                ".".to_string(),
            ),
            support: ("1".to_string(), ".".to_string()),
            std_dev: (".".to_string(), ".".to_string()),
            score: (".".to_string(), ".".to_string()),
            motif: (single[0].clone(), ".".to_string()),
            lps: (single[1].clone(), ".".to_string()),
            lps_motif: (single[2].clone(), ".".to_string()),
            somatic_info_field,
            outliers: "".to_string(),
            n_clusters: "".to_string(),
            dbscan_rb: "".to_string(),
            time_taken,
            ps,
            flags: if flag.is_empty() {
                "".to_string()
            } else {
                format!("{};", flag.join(";"))
            },
            allele: (".".to_string(), ".".to_string()),
            haploid: chrom_is_haploid(args, &repeat.chrom),
        }
    }
}

fn length_ratio(seq1: &str, seq2: &str) -> f32 {
    let length1 = seq1.len();
    let length2 = seq2.len();
    length1.min(length2) as f32 / length1.max(length2) as f32
}

/// The similarity rule as configured on the command line.
pub fn similarity_rule(args: &Cli) -> SimilarityRule {
    // the hidden knobs win when set, so a sweep can still address the three thresholds
    // separately; otherwise the rule comes from --priority
    if args.ref_max_edits >= 0 || args.ref_edit_divisor > 0 || args.ref_edit_inclusive {
        return SimilarityRule {
            max_edits: args.ref_max_edits,
            divisor: if args.ref_edit_divisor > 0 {
                args.ref_edit_divisor
            } else {
                20
            },
            inclusive: args.ref_edit_inclusive,
        };
    }
    match args.priority {
        // `expanded` folds small differences away by skipping the locus entirely; what it
        // does report is labelled as for balanced
        crate::Priority::Expanded | crate::Priority::Balanced => {
            SimilarityRule { max_edits: -1, divisor: 50, inclusive: false }
        }
        crate::Priority::Sensitive => {
            SimilarityRule { max_edits: 0, divisor: 20, inclusive: false }
        }
        crate::Priority::Precise => SimilarityRule { max_edits: -1, divisor: 20, inclusive: true },
    }
}

fn determine_genotypes(
    repeat_ref_sequence: &str,
    allele1: &str,
    allele2: &str,
    rule: SimilarityRule,
    merge_similar: bool,
) -> (String, String) {
    // STR genotyping logic with clear decision matrix
    //
    // Strategy:
    // 1. Check if each allele is similar enough to reference (5% edit distance threshold)
    // 2. Check if alleles are similar to each other (for homozygous calls)
    // 3. Use match statement to handle all combinations explicitly
    //
    // Key principle: Both alleles can be called as reference (0|0) if they both
    // meet the similarity threshold, even if they differ slightly from each other

    // Handle missing alleles
    if allele1 == "." && allele2 == "." {
        return (String::from("."), String::from("."));
    } else if allele1 == "." {
        let gt2 = if is_similar_to_ref_with(allele2, repeat_ref_sequence, rule) {
            "0"
        } else {
            "1"
        };
        return (String::from("."), String::from(gt2));
    } else if allele2 == "." {
        let gt1 = if is_similar_to_ref_with(allele1, repeat_ref_sequence, rule) {
            "0"
        } else {
            "1"
        };
        return (String::from(gt1), String::from("."));
    }

    // Determine if each allele matches reference
    let allele1_is_ref = is_similar_to_ref_with(allele1, repeat_ref_sequence, rule);
    let allele2_is_ref = is_similar_to_ref_with(allele2, repeat_ref_sequence, rule);

    // Determine genotypes based on reference matching
    // Only compute alleles_same if needed (when neither matches ref)
    let genotypes = match (allele1_is_ref, allele2_is_ref) {
        // Both match reference -> 0|0
        (true, true) => ("0", "0"),

        // One matches ref, the other doesn't
        (true, false) => ("0", "1"),
        (false, true) => ("1", "0"),

        // Neither matches reference - now we need to check if they're similar to each other
        (false, false) => {
            // without merging only identical sequences are one allele, so a second allele
            // that differs by an SNV keeps its own sequence in ALT instead of being dropped
            let same = if merge_similar {
                are_alleles_similar(allele1, allele2)
            } else {
                allele1 == allele2
            };
            if same {
                ("1", "1") // Similar to each other
            } else {
                ("1", "2") // Different from each other
            }
        }
    };

    (String::from(genotypes.0), String::from(genotypes.1))
}

// Genotype a single allele on a haploid chromosome: "0" (reference), "1" (expansion/non-ref),
// or "." (missing). The VCF spec asks for a single allele value at haploid loci.
fn determine_haploid_genotype(
    repeat_ref_sequence: &str,
    allele: &str,
    rule: SimilarityRule,
) -> String {
    if allele == "." {
        String::from(".")
    } else if is_similar_to_ref_with(allele, repeat_ref_sequence, rule) {
        String::from("0")
    } else {
        String::from("1")
    }
}

// Check if an allele is similar enough to reference to be called as ref (0)
/// How much an allele may differ from the reference and still be reported as reference.
///
/// Three thresholds were stacked here and had to be separated before any could be measured:
/// a 0.9 length-ratio prefilter, a `len/20` floor division, and a strictly-less-than
/// comparison that quietly costs one more edit. The effective tolerance was therefore
/// `floor(len/20) - 1` edits: zero below 40 bases, then growing with the reference length
/// for no reason connected to read noise.
///
/// Measured consequence: of the loci a corrected consensus reports as 1-2 bases from the
/// reference, 94 of 98 were being rounded to 0/0 here rather than by the length estimate.
/// The allele length was right in RB all along; the genotype logic discarded it.
#[derive(Clone, Copy, Debug)]
pub struct SimilarityRule {
    /// Fixed edit tolerance, when >= 0. Negative keeps the length-scaled rule below.
    pub max_edits: i32,
    /// Divisor for the length-scaled rule (20 = 5% of the reference length).
    pub divisor: usize,
    /// Compare with `<=` rather than `<`, so the stated tolerance is the real one.
    pub inclusive: bool,
}

impl Default for SimilarityRule {
    fn default() -> Self {
        Self { max_edits: -1, divisor: 20, inclusive: false }
    }
}

fn is_similar_to_ref_with(allele: &str, reference: &str, rule: SimilarityRule) -> bool {
    if allele == reference {
        return true;
    }
    if length_ratio(allele, reference) < 0.9 {
        return false;
    }
    let threshold = if rule.max_edits >= 0 {
        rule.max_edits as usize
    } else {
        reference.len().checked_div(rule.divisor).unwrap_or(0)
    };
    if threshold == 0 && !rule.inclusive {
        return false;
    }
    let edit_distance = levenshtein(allele, reference);
    if rule.inclusive {
        edit_distance <= threshold
    } else {
        edit_distance < threshold
    }
}

#[allow(dead_code)]
fn is_similar_to_ref(allele: &str, reference: &str) -> bool {
    // Exact match
    if allele == reference {
        debug!("  is_similar_to_ref: exact match");
        return true;
    }

    // Quick length-based filter: if length ratio <0.9, lengths too different
    // This is consistent with are_alleles_similar()
    let len_ratio = length_ratio(allele, reference);
    if len_ratio < 0.9 {
        debug!("  is_similar_to_ref: length ratio {} < 0.9, rejecting", len_ratio);
        return false;
    }

    // Use 5% edit distance threshold (same as original implementation)
    // Integer division means we're conservative
    // For 12bp: threshold = 0, so only exact matches pass
    // For 60bp: threshold = 3, so up to 2bp differences allowed
    // For 300bp: threshold = 15, so up to 14bp differences allowed
    let threshold = reference.len() / 20; // 5%, floor division

    // Optimization: if threshold is 0, we already checked for exact match above
    // No point computing expensive levenshtein distance - result will be false
    if threshold == 0 {
        debug!("  is_similar_to_ref: threshold is 0, rejecting");
        return false;
    }

    let edit_distance = levenshtein(allele, reference);
    let result = edit_distance < threshold; // Strictly less than (not <=)
    debug!(
        "  is_similar_to_ref: edit_distance {} vs threshold {}, result: {}",
        edit_distance, threshold, result
    );

    result
}

// Check if two alleles should be considered the same allele
// For STRs, focus on length similarity (same repeat count) rather than exact sequence
fn are_alleles_similar(allele1: &str, allele2: &str) -> bool {
    // Exact match
    if allele1 == allele2 {
        return true;
    }

    // For STRs, alleles with same length but different interruptions/SNPs
    // are often considered the same allele variant
    // Use length ratio >0.9 AND edit distance <10% as criteria
    let len_ratio = length_ratio(allele1, allele2);
    if len_ratio < 0.9 {
        return false;
    }

    // If lengths very similar, check edit distance
    // Allow up to 5% differences (accounts for sequencing errors, SNPs in repeat)
    let max_len = allele1.len().max(allele2.len());
    let threshold = std::cmp::max(1, max_len / 20); // 5%
    let edit_distance = levenshtein(allele1, allele2);

    edit_distance < threshold
}

impl VCFRecord {
    // GT field: a single allele value on haploid chromosomes ("1"), an allele pair otherwise ("1|0").
    /// The two alleles are only *phased* when they came from reads a phasing tool had
    /// already assigned to haplotypes, which is exactly the case where that tool also gave
    /// us a phase set. Alleles produced by clustering unphased reads are two alleles of one
    /// genotype and nothing more, so they get the unphased separator: writing `|` there
    /// would assert a phase relationship with every other variant on the chromosome, which
    /// is a claim STRdust cannot make.
    fn genotype_separator(&self) -> &'static str {
        if self.ps.is_some() { "|" } else { "/" }
    }

    fn genotype_field(&self) -> String {
        if self.haploid {
            self.allele.0.clone()
        } else {
            format!("{}{}{}", self.allele.0, self.genotype_separator(), self.allele.1)
        }
    }

    // A per-allele FORMAT value: a single value on haploid chromosomes, a comma-separated pair otherwise.
    fn per_allele(&self, values: &(String, String)) -> String {
        if self.haploid {
            values.0.clone()
        } else {
            format!("{},{}", values.0, values.1)
        }
    }
}

impl fmt::Display for VCFRecord {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        match &self.alt_seq {
            Some(alts) => {
                let (FORMAT, ps) = match self.ps {
                    Some(ps) => ("GT:RB:FRB:MRL:SUP:SC:MOT:LPS:LPSM:PS", format!(":{}", ps)),
                    None => ("GT:RB:FRB:MRL:SUP:SC:MOT:LPS:LPSM", "".to_string()),
                };
                write!(
                    f,
                    "{chrom}\t{start}\t{id}\t{ref}\t{alt}\t.\t.\t{flags}END={end};STDEV={stdev}{somatic}{outliers}{n_clusters}{dbscan_rb}{time_taken}\t{FORMAT}\t{gt}:{rb}:{frb}:{mrl}:{sup}:{sc}:{mot}:{lps}:{lpsm}{ps}",
                    chrom = self.chrom,
                    start = self.start,
                    id = self.id,
                    flags = self.flags,
                    end = self.end,
                    ref = self.ref_seq,
                    alt = alts,
                    stdev = self.per_allele(&self.std_dev),
                    somatic = self.somatic_info_field,
                    outliers = self.outliers,
                    n_clusters = self.n_clusters,
                    dbscan_rb = self.dbscan_rb,
                    time_taken = self.time_taken,
                    gt = self.genotype_field(),
                    rb = self.per_allele(&self.length),
                    frb = self.per_allele(&self.full_length),
                    mrl = self.per_allele(&self.median_length),
                    sup = self.per_allele(&self.support),
                    sc = self.per_allele(&self.score),
                    mot = self.per_allele(&self.motif),
                    lps = self.per_allele(&self.lps),
                    lpsm = self.per_allele(&self.lps_motif),
                )
            }
            // every constructor now supplies an ALT, even if it is "."
            None => unreachable!("VCFRecord::alt_seq is always set"),
        }
    }
}

impl Ord for VCFRecord {
    fn cmp(&self, other: &Self) -> Ordering {
        human_compare(&self.chrom, &other.chrom).then(self.start.cmp(&other.start))
    }
}

impl PartialOrd for VCFRecord {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl PartialEq for VCFRecord {
    fn eq(&self, other: &Self) -> bool {
        (self.chrom.clone(), &self.start) == (other.chrom.clone(), &other.start)
    }
}

impl Eq for VCFRecord {}

pub fn write_vcf_header(args: &Cli, catalog: Option<&str>) {
    // STRdust uses nothing beyond VCF 4.2, and declaring the oldest sufficient version
    // keeps the output readable by tooling that rejects versions it does not know.
    println!(r#"##fileformat=VCFv4.2"#);
    // get absolute path to fasta file
    let path = std::fs::canonicalize(&args.fasta)
        .unwrap_or_else(|err| panic!("Failed getting absolute path to fasta: {err}"));
    println!(r#"##reference={}"#, path.to_str().expect("Failed converting path to string"));
    // get the version of this crate
    let version = env!("CARGO_PKG_VERSION");
    println!(r#"##source=STRdust v{}"#, version);
    // write all arguments to the header
    println!(r#"##command=STRdust {}"#, std::env::args().collect::<Vec<String>>().join(" "));
    // a downloaded catalog (--pathogenic) can change between runs: record which one this was
    if let Some(catalog) = catalog {
        println!(r#"##catalog={catalog}"#);
    }
    // call faidx to make sure the fasta index exists, we'll need this anyway when genotyping
    let _ = faidx::Reader::from_path(&args.fasta)
        .unwrap_or_else(|err| panic!("Failed opening fasta: {err}"));

    let mut fai_file =
        std::fs::File::open(format!("{0}.fai", args.fasta)).expect("Can't open .fai file");
    // parse the fasta index file
    let mut buf = String::new();
    fai_file
        .read_to_string(&mut buf)
        .expect("Can't read fai file");
    for contig in buf.lines() {
        let mut contig = contig.split_whitespace();
        let name = contig.next().unwrap();
        let length = contig.next().unwrap().parse::<usize>().unwrap();
        println!(r#"##contig=<ID={},length={}>"#, name, length);
    }
    println!(
        r#"##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the repeat interval">"#
    );
    println!(
        r#"##INFO=<ID=STDEV,Number=.,Type=Integer,Description="Standard deviation of the repeat length per allele (one value on haploid chromosomes, two otherwise)">"#
    );
    println!(
        r#"##INFO=<ID=SEQS,Number=1,Type=String,Description="Sequences supporting the two alleles">"#
    );
    println!(
        r#"##INFO=<ID=OUTLIERS,Number=1,Type=String,Description="Sequences of the reads behind EXPANSION_OUTLIER, more than 2x longer than the longer called allele">"#
    );
    println!(
        r#"##INFO=<ID=NCLUSTERS,Number=1,Type=Integer,Description="Number of read clusters found by the DBSCAN phasing strategy (>2 indicates a complex multi-population locus)">"#
    );
    println!(
        r#"##INFO=<ID=CLUSTERFAILURE,Number=0,Type=Flag,Description="If unphased input failed to form any haplotype cluster (reported as homozygous)">"#
    );
    println!(
        r#"##INFO=<ID=EXPANSION_OUTLIER,Number=0,Type=Flag,Description="At least 2 reads are more than 2x longer than the longer called allele, suggesting a larger expansion missed by both alleles. In a phased run the reads of both haplotypes and the untagged reads are counted">"#
    );
    println!(
        r#"##INFO=<ID=IMPRECISE_LENGTH,Number=0,Type=Flag,Description="A called allele has a wide read-length spread (coefficient of variation > 0.2); the reported consensus length may not be representative">"#
    );
    println!(
        r#"##INFO=<ID=DISCORDANT_LENGTH,Number=0,Type=Flag,Description="With --unphased both: the reported Ward call and the DBSCAN call differ by more than 2x on the longer allele; see DBSCAN_RB (QC only, fires liberally)">"#
    );
    println!(
        r#"##INFO=<ID=DBSCAN_RB,Number=2,Type=Integer,Description="With --unphased both: DBSCAN allele lengths relative to reference, reported when DISCORDANT_LENGTH is set">"#
    );
    println!(
        r#"##INFO=<ID=UNSPANNED_EXPANSION,Number=1,Type=Integer,Description="Number of reads ending in a large clip at the repeat that point to an allele the call does not contain: at a no-call, at an allele reported unresolved (e.g. 0|.) for lack of spanning reads, or more than 200 bp past the allele called for them, which is then likely too short">"#
    );
    println!(
        r#"##INFO=<ID=UNSPANNED_LEN,Number=2,Type=Integer,Description="With UNSPANNED_EXPANSION: median and maximum length of the clips it counts, in bases, comparable to FRB. A clip is a lower bound on the length of the allele its read did not span: the median is a conservative size, the maximum the tightest bound, which a single stray clip can inflate">"#
    );
    println!(
        r#"##INFO=<ID=UNTAGGED_FALLBACK,Number=0,Type=Flag,Description="Phased input, but far more reads than the sample average carry no HP tag here and they point to an allele longer than both phased ones, as when an expansion's reads are clipped too short to be phased: all reads were split by clustering as with --unphased, so the genotype is unphased">"#
    );
    println!(
        r#"##INFO=<ID=UNPHASED_FALLBACK,Number=0,Type=Flag,Description="Phased input, but the HP tags at this locus could not give both haplotypes --support reads (counting only the phase set most tagged reads carry): all reads, tagged and untagged, were split by clustering as with --unphased, so the genotype is unphased">"#
    );
    println!(
        r#"##INFO=<ID=QUICKREF,Number=0,Type=Flag,Description="Locus identified as homozygous reference via fast CIGAR check, alignment skipped">"#
    );
    if args.debug {
        println!(
            r#"##INFO=<ID=TIME,Number=1,Type=String,Description="Thread CPU time taken to genotype the repeat (debug mode only)">"#
        );
    }
    println!(r#"##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">"#);
    println!(
        r#"##FORMAT=<ID=RB,Number=.,Type=Integer,Description="Repeat length per allele in bases relative to reference (one value on haploid chromosomes, two otherwise)">"#
    );
    println!(
        r#"##FORMAT=<ID=FRB,Number=.,Type=Integer,Description="Full repeat length per allele in bases (one value on haploid chromosomes, two otherwise)">"#
    );
    println!(
        r#"##FORMAT=<ID=MRL,Number=.,Type=Integer,Description="Median read length per allele's cluster in bases relative to reference, robust to a long length tail (one value on haploid chromosomes, two otherwise)">"#
    );
    println!(r#"##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set identifier">"#);
    println!(
        r#"##FORMAT=<ID=SUP,Number=.,Type=Integer,Description="Read support per allele (one value on haploid chromosomes, two otherwise)">"#
    );
    println!(
        r#"##FORMAT=<ID=SC,Number=.,Type=Integer,Description="Cost of aligning the consensus back to its read graph per allele, lower is better (one value on haploid chromosomes, two otherwise)">"#
    );
    println!(
        r#"##FORMAT=<ID=MOT,Number=.,Type=String,Description="Repeat units of each allele, detected from its sequence rather than taken from the catalog: up to three units of period 1-100 joined by '/', strongest first (e.g. AAAAG/AAGGG for a motif switch, CAG/CAA for interruptions), each in the rotation the reference repeat reads in; '.' if no tandem repeat is found (one value on haploid chromosomes, two otherwise)">"#
    );
    println!(
        r#"##FORMAT=<ID=LPS,Number=.,Type=Integer,Description="Longest pure segment per allele in bases: the longest run of consecutive copies of one repeat unit without interruption, flanks excluded (as in Danzi et al.). Interruptions such as CAA in CAG end it; '.' if no tandem repeat is found (one value on haploid chromosomes, two otherwise)">"#
    );
    println!(
        r#"##FORMAT=<ID=LPSM,Number=.,Type=String,Description="Repeat unit of the longest pure segment of each allele, in the rotation the reference repeat reads in (one value on haploid chromosomes, two otherwise)">"#
    );
    let name = match &args.sample {
        Some(name) => name,
        None => {
            // use basename of bam and remove file extension

            std::path::Path::new(&args.bam)
                .file_stem()
                .unwrap()
                .to_str()
                .unwrap()
        }
    };
    println!("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{name}",);
}

#[cfg(test)]
fn test_cli() -> Cli {
    Cli {
        bam: String::from("test_data/small-test-phased.bam"),
        fasta: String::from("test_data/chr7.fa.gz"),
        region: None,
        region_file: None,
        pathogenic: false,
        minlen: 5,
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
    }
}

#[cfg(test)]
#[test]
fn test_write_vcf_header_from_bam() {
    write_vcf_header(&test_cli(), None);
}

#[test]
fn test_write_vcf_header_from_name() {
    let args = Cli {
        bam: String::from("test_data/small-test-phased.bam"),
        fasta: String::from("test_data/chr7.fa.gz"),
        region: None,
        region_file: None,
        pathogenic: false,
        minlen: 5,
        support: 1,
        mapq: 10,
        somatic: false,
        unphased: Some(crate::PhasingStrategy::Ward),
        find_outliers: false,
        untagged_baseline: crate::untagged::DEFAULT_BASELINE,
        min_haplotype_fraction: 0.1,
        threads: 1,
        sample: Some("test_sample".to_string()),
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
    write_vcf_header(&args, Some("STRchive v0.0.0 (https://example.org), retrieved 2026-01-01"));
}

#[test]
fn test_rb_is_full_length_minus_reference_length() {
    // the annotated repeat spans end - start + 1 reference bases, which is the length of
    // the REF sequence written to the record; RB and MRL are measured against that
    let consensus = Consensus {
        seq: Some("A".repeat(30)),
        support: 10,
        std_dev: 1,
        score: 5,
        median_length: 28,
        imprecise: false,
    };
    let repeat_ref_sequence = "A".repeat(9); // chr1:1001-1009 in STRdust coordinates
    let allele = Allele::from_consensus(consensus, repeat_ref_sequence.len());
    assert_eq!(allele.full_length, "30");
    assert_eq!(allele.length, "21", "RB must equal FRB - len(REF)");
    assert_eq!(allele.median_length, "19", "MRL is measured against the same length");
}

#[test]
fn test_rb_of_a_reference_length_allele_is_zero() {
    let repeat_ref_sequence = "CAG".repeat(5); // 15 bases
    let consensus = Consensus {
        seq: Some(repeat_ref_sequence.clone()),
        support: 8,
        std_dev: 0,
        score: 1,
        median_length: repeat_ref_sequence.len(),
        imprecise: false,
    };
    let allele = Allele::from_consensus(consensus, repeat_ref_sequence.len());
    assert_eq!(allele.length, "0");
    assert_eq!(allele.median_length, "0");
}

#[test]
fn test_determine_genotypes() {
    let repeat_ref_sequence = "ATCATCATCATC";
    let allele1 = "ATCATCATCATC";
    let allele2 = "ATCATCATCATC";
    let (genotype1, genotype2) =
        determine_genotypes(repeat_ref_sequence, allele1, allele2, SimilarityRule::default(), true);
    assert_eq!(genotype1, "0");
    assert_eq!(genotype2, "0");
}

#[test]
fn test_determine_genotypes2() {
    let repeat_ref_sequence = "ATCATCATCATC";
    let allele1 = "ATCATCATCATC";
    let allele2 = "ATCATCATCATG";
    let (genotype1, genotype2) =
        determine_genotypes(repeat_ref_sequence, allele1, allele2, SimilarityRule::default(), true);
    assert_eq!(genotype1, "0");
    assert_eq!(genotype2, "1");
}

#[test]
fn test_determine_genotypes3() {
    let repeat_ref_sequence = "ATCATCATCATCATCATCATCATCATCATCATCATCATCATCATCATCATCATCATCATC";
    let allele1 = "ATCATCATCATCATCATCATCATCATCATCATCATCATCATCATCATC";
    let allele2 = "ATCATCATCATCATCATCATCATCATCATCATCATCATCATCATCATCATCATCATCATG";
    let (genotype1, genotype2) =
        determine_genotypes(repeat_ref_sequence, allele1, allele2, SimilarityRule::default(), true);
    assert_eq!(genotype1, "1");
    assert_eq!(genotype2, "0");
}

#[test]
fn test_determine_genotypes4() {
    let repeat_ref_sequence = "GGAGGAGGAGGAGGA";
    let allele1 = "GGAGGAGGAGGAGGAGGAGGAGGA";
    let allele2 = "GGAGGAGGAGGAGGAGGAGGAGGAAGGAGGAGGAGGAGGAGGAGGA";
    let (genotype1, genotype2) =
        determine_genotypes(repeat_ref_sequence, allele1, allele2, SimilarityRule::default(), true);
    assert_eq!(genotype1, "1");
    assert_eq!(genotype2, "2");
}

#[test]
fn test_determine_genotypes5() {
    let repeat_ref_sequence = "GGAGGAGGAGGAGGA";
    let allele1 = "GGAGGAGGAGGAGGAGGAGGAGGAAGGAGGAGGAGGAGGAGGAGGA";
    let allele2 = "GGAGGAGGAGGAGGAGGAGGAGGAAGGAGGAGGAGGAGGAGGAGGA";
    let (genotype1, genotype2) =
        determine_genotypes(repeat_ref_sequence, allele1, allele2, SimilarityRule::default(), true);
    assert_eq!(genotype1, "1");
    assert_eq!(genotype2, "1");
}

#[test]
fn test_determine_genotypes6() {
    let repeat_ref_sequence = "GGAGGAGGAGGAGGA";
    let allele1 = "GGAGGAGGAGGAGGAGGAGGAGGAAGGAGGAGGAGGAGGAGGAGGA";
    let allele2 = "GGAGGAGGAGGAGGAGGAGGAGGAAGGAGGAGGAGGAGGAGGAGTA";
    let (genotype1, genotype2) =
        determine_genotypes(repeat_ref_sequence, allele1, allele2, SimilarityRule::default(), true);
    assert_eq!(genotype1, "1");
    assert_eq!(genotype2, "1");
}

#[test]
fn test_determine_genotypes7() {
    let repeat_ref_sequence = "GGAGGAGGAGGAGGA";
    let allele1 = "GGAGGAGGAGGAGGAGGAGGAGGAAGGAGGAGGAGGAGGAGGAGGA";
    let allele2 = ".";
    let (genotype1, genotype2) =
        determine_genotypes(repeat_ref_sequence, allele1, allele2, SimilarityRule::default(), true);
    assert_eq!(genotype1, "1");
    assert_eq!(genotype2, ".");
}

#[test]
fn alleles_differing_by_an_snv_stay_two_alleles_without_merging() {
    let reference = "AACCTGCTGC".repeat(20); // 200 bp
    let mut a1 = "AACCTGCTGC".repeat(24); // 240 bp: clearly not reference
    let mut a2 = a1.clone();
    a2.replace_range(100..101, "G"); // one substitution: 1 of 240 edits
    let rule = SimilarityRule { max_edits: 0, divisor: 20, inclusive: false };
    assert_eq!(determine_genotypes(&reference, &a1, &a2, rule, true), ("1".into(), "1".into()));
    assert_eq!(determine_genotypes(&reference, &a1, &a2, rule, false), ("1".into(), "2".into()));
    a1.clone_from(&a2);
    assert_eq!(determine_genotypes(&reference, &a1, &a2, rule, false), ("1".into(), "1".into()));
    // with max_edits 0 an allele one substitution from the reference is no longer reference
    let mut snv = reference.clone();
    snv.replace_range(50..51, "G");
    assert_eq!(
        determine_genotypes(&reference, &reference, &snv, rule, false),
        ("0".into(), "1".into())
    );
    let balanced = SimilarityRule { max_edits: -1, divisor: 50, inclusive: false };
    assert_eq!(
        determine_genotypes(&reference, &reference, &snv, balanced, true),
        ("0".into(), "0".into())
    );
}

#[test]
fn test_determine_haploid_genotype() {
    let repeat_ref_sequence = "ATCATCATCATCATCATCATCATCATCATCATCATCATCATCATCATCATCATCATCATC";
    // Reference-matching allele -> 0
    assert_eq!(
        determine_haploid_genotype(
            repeat_ref_sequence,
            repeat_ref_sequence,
            SimilarityRule::default()
        ),
        "0"
    );
    // Expanded allele -> 1
    let expanded = "ATCATCATCATCATCATCATCATCATCATCATCATCATCATCATCATCATCATCATCATCATCATCATCATCATCATC";
    assert_eq!(
        determine_haploid_genotype(repeat_ref_sequence, expanded, SimilarityRule::default()),
        "1"
    );
    // Missing allele -> .
    assert_eq!(
        determine_haploid_genotype(repeat_ref_sequence, ".", SimilarityRule::default()),
        "."
    );
}

// A minimal record builder for testing the ploidy-aware Display output.
#[cfg(test)]
fn test_record(haploid: bool, allele: (&str, &str), alt: Option<&str>) -> VCFRecord {
    let pair = || ("10".to_string(), "20".to_string());
    VCFRecord {
        chrom: "chrX".into(),
        start: 100,
        id: ".".to_string(),
        end: 130,
        ref_seq: "ATCATCATCATCATCATCATCATCATCATC".to_string(),
        alt_seq: alt.map(|a| a.to_string()),
        length: pair(),
        full_length: pair(),
        median_length: pair(),
        support: pair(),
        std_dev: pair(),
        score: pair(),
        motif: ("ATC".to_string(), "ATC".to_string()),
        lps: ("30".to_string(), "27".to_string()),
        lps_motif: ("ATC".to_string(), "ATC".to_string()),
        somatic_info_field: "".to_string(),
        outliers: "".to_string(),
        n_clusters: "".to_string(),
        dbscan_rb: "".to_string(),
        time_taken: "".to_string(),
        ps: None,
        flags: "".to_string(),
        allele: (allele.0.to_string(), allele.1.to_string()),
        haploid,
    }
}

#[test]
fn test_display_haploid_single_values() {
    // Haploid record: single GT value and single per-allele FORMAT values.
    let record = test_record(true, ("1", "."), Some("ATCATCATC"));
    let line = format!("{record}");
    let sample = line.split('\t').next_back().unwrap();
    assert_eq!(sample, "1:10:10:10:10:10:ATC:30:ATC");
    assert!(line.contains("STDEV=10\t") || line.contains("STDEV=10;"));
}

#[test]
fn test_display_diploid_pair_values() {
    // Without a phase set the alleles came from clustering, so the GT is unphased.
    let record = test_record(false, ("1", "0"), Some("ATCATCATC"));
    let line = format!("{record}");
    let sample = line.split('\t').next_back().unwrap();
    assert_eq!(sample, "1/0:10,20:10,20:10,20:10,20:10,20:ATC,ATC:30,27:ATC,ATC");
    assert!(line.contains("STDEV=10,20"));
}

#[test]
fn test_display_phased_record_uses_phased_separator() {
    // A phase set means a phasing tool assigned the reads to haplotypes, so `|` is earned
    // and PS is reported alongside it.
    let mut record = test_record(false, ("1", "2"), Some("ATCATCATC,ATCATC"));
    record.ps = Some(12345);
    let line = format!("{record}");
    let sample = line.split('\t').next_back().unwrap();
    assert!(sample.starts_with("1|2:"), "expected phased GT, got {sample}");
    assert!(sample.ends_with(":12345"), "phased records carry PS, got {sample}");
    assert!(line.contains("GT:RB:FRB:MRL:SUP:SC:MOT:LPS:LPSM:PS"));
}

#[test]
fn test_info_field_has_no_empty_key() {
    // A reference call - ALT ".", as QUICKREF emits - must not end its INFO on a bare ';'.
    // This used to be constructed with no ALT at all; that state no longer exists, since
    // every record now goes through the same FORMAT.
    let record = test_record(false, ("0", "0"), Some("."));
    let line = format!("{record}");
    let info = line.split('\t').nth(7).unwrap();
    assert!(!info.ends_with(';'), "INFO must not end in an empty key: {info}");
    assert!(info.contains("END=130"));
}

#[test]
fn test_display_haploid_missing() {
    // Missing haploid call must be a single ".", not "./.".
    let record = test_record(true, (".", "."), Some("."));
    let line = format!("{record}");
    let sample = line.split('\t').next_back().unwrap();
    assert!(sample.starts_with("."), "expected single-dot GT, got {sample}");
    assert!(!sample.starts_with(".|."), "haploid missing must not be diploid ./.");
}

#[cfg(test)]
fn test_interval() -> crate::repeats::RepeatInterval {
    crate::repeats::RepeatInterval {
        chrom: std::sync::Arc::from("chr7"),
        start: 100,
        end: 130,
        created: None,
        id: None,
    }
}

#[cfg(test)]
fn sample_column(record: &VCFRecord) -> (String, String) {
    let line = format!("{record}");
    let fields: Vec<&str> = line.split('\t').collect();
    (fields[8].to_string(), fields[9].to_string())
}

#[test]
fn test_display_quick_reference_has_repeat_fields_of_the_reference() {
    let mut args = test_cli();
    args.haploid = None;
    let reference = "CAG".repeat(10);
    let record = VCFRecord::quick_reference(&test_interval(), &reference, vec![], &args);
    let (format, sample) = sample_column(&record);
    assert_eq!(format, "GT:RB:FRB:MRL:SUP:SC:MOT:LPS:LPSM");
    assert_eq!(sample, "0/0:0,0:30,30:0,0:.,.:.,.:CAG,CAG:30,30:CAG,CAG");
}

#[test]
fn test_display_missing_genotype_has_empty_repeat_fields() {
    let mut args = test_cli();
    args.haploid = None;
    let record =
        VCFRecord::missing_genotype(&test_interval(), &"CAG".repeat(10), "1".to_string(), &args);
    let (format, sample) = sample_column(&record);
    let n = format.split(':').count();
    assert_eq!(sample.split(':').count(), n, "{format} vs {sample}");
    assert!(sample.ends_with(":.,.:.,.:.,."), "{sample}");
}

#[test]
fn test_display_single_read_fills_the_first_allele_only() {
    let mut args = test_cli();
    args.haploid = None;
    let reference = "CAG".repeat(10);
    let read = format!("{}CAA{}", "CAG".repeat(12), "CAG".repeat(3));
    let record =
        VCFRecord::single_read(&read, &test_interval(), &reference, None, Some(7), vec![], &args);
    let (format, sample) = sample_column(&record);
    assert_eq!(format, "GT:RB:FRB:MRL:SUP:SC:MOT:LPS:LPSM:PS");
    let fields: Vec<&str> = sample.split(':').collect();
    assert_eq!(fields.len(), 10, "{sample}");
    assert_eq!(&fields[7..], ["36,.", "CAG,.", "7"]);
}
