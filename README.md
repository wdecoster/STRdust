# STRdust

STRdust is a tandem repeat genotyper for long reads. It reports the length and sequence of each repeat allele in VCF format.

STRdust was developed while investigating the [pathogenic GOLGA8A repeat expansion](https://www.nature.com/articles/s41588-026-02537-7), and finding expansions remains its priority, including flagging those too long for the reads to span. It also measures ordinary repeats accurately: on 42,402 loci in HG002 (ONT R10, phased), 97.15% of calls had the exact length and 96.57% the exact sequence of the T2T Q100 assembly. In [a published benchmark of repeat genotypers](https://www.biorxiv.org/content/10.64898/2026.02.28.708646v1), STRdust v0.16.0 was the best of the tested tools at detecting pathogenic alleles. The [living TR benchmark dashboard](https://wdecoster.github.io/gigabaseorgigabyte/trbench/) follows each new release of the tested genotypers on nanopore data. On its panel of 27 samples with a lab-measured pathogenic expansion, STRdust genotypes all 27 and sizes 76% of alleles within 10% of the lab size, together with the best tools, but not ahead of them.

**Contents:** [Installation](#installation) · [Quick start](#quick-start) · [Arguments](#all-arguments) · [Input and modes](#input-and-modes) · [Output](#output) · [Tuning](#tuning-and-hardcoded-parameters) · [Citation](#citation)

## Installation

For most users, the easiest option is a ready-to-use binary from the [releases](https://github.com/wdecoster/STRdust/releases). Put it in a directory on your `$PATH`, and make it executable with `chmod +x STRdust` if needed.

To build from source with cargo:

```bash
git clone https://github.com/wdecoster/STRdust.git
cd STRdust
cargo build --release
```

## Quick start

```bash
STRdust -r chr7:154654404-154654432 reference.fa sample.cram > sample.vcf
STRdust --pathogenic reference.fa sample.cram | bgzip > sample.vcf.gz
STRdust -R targets.bed --haploid chrX,chrY reference.fa male_sample.cram | bgzip > repeats.vcf.gz
STRdust --unphased ward -R targets.bed reference.fa unphased_sample.cram | bgzip > repeats.vcf.gz
```

The `test_data` directory has a small example dataset:

```bash
STRdust -r chr7:154654404-154654432 test_data/chr7.fa.gz test_data/small-test-phased.bam > small-test-phased.vcf
```

## All arguments

```text
    STRdust [OPTIONS] <FASTA> <BAM>

ARGS:
    <FASTA>    reference genome used for alignment
    <BAM>      bam/cram file to call STRs in (local path or URL)

SPECIFY ONE OF:
    -r, --region <REGION>              region string to genotype expansion in (format: chr:start-end, 1-based inclusive)
    -R, --region-file <REGION_FILE>    Bed file with region(s) to genotype expansion(s) in (supports .bed and .bed.gz)
        --pathogenic                   Genotype the pathogenic STRs from STRchive

OPTIONS:
    -m, --minlen <MINLEN>              minimal length of an insertion at the junction to count towards the allele [default: 4]
        --priority <PRIORITY>          'expanded', 'sensitive', 'balanced' or 'precise' [default: sensitive]
    -s, --support <SUPPORT>            minimal number of supporting reads per haplotype [default: 3]
        --mapq <MAPQ>                  minimum mapping quality of a read to be used [default: 10]
    -t, --threads <THREADS>            Number of parallel threads to use [default: 1]
        --sample <SAMPLE>              Sample name to use in VCF header, if not provided, the bam file name is used
        --somatic                      Print information on somatic variability
        --unphased <STRATEGY>          Reads are not phased: cluster them with 'ward', 'dbscan' or 'both'
                                       ward: length-weighted Levenshtein — the general choice
                                       dbscan: k-mer composition — for alleles differing in motif, not length
                                       both: run both, report Ward, flag discordance (QC for complicated regions)
        --consensus-reads              Maximum number of reads to use to build the consensus sequence [default: 20]
        --max-number-reads             Max number of reads to extract per locus for genotyping (-1 for all reads) [default: 60]
        --max-locus <MAX_LOCUS>        Maximum locus size to consider; larger intervals are filtered out
        --min-haplotype-fraction <F>   Minimum fraction of reads for a cluster to be a haplotype (only with --unphased) [default: 0.1]
        --haploid <HAPLOID>            comma-separated list of haploid (sex) chromosomes, or 'infer' to decide from the depth of chrX and chrY relative to the autosomes (takes seconds)
        --alignment-all                Always use full alignment (disable fast reference check via CIGAR)
        --mode <MODE>                  How to recover the repeat sequence from a read: 'fast' or 'sensitive' [default: fast]
        --fast-flank <FAST_FLANK>      How far outside the interval an insertion still counts, with --mode fast [default: 20]
        --sorted                       Sort output by chrom, start and end
        --debug                        Debug mode
    -h, --help                         Print help information
    -V, --version                      Print version information
```

Some general notes:

- BED files can be plain text or gzipped (`.bed` or `.bed.gz`).
- `--pathogenic` genotypes the pathogenic repeats from STRchive, currently for GRCh38 only.
- Fewer `--consensus-reads` is faster, but the consensus is then built from a random subset of reads. With somatic length variation, a small subset may not represent the true repeat length.

## Input and modes

### Phased reads (default)

Without `--unphased`, reads are assigned to haplotypes by their `HP` tag (as written by WhatsHap, HiPhase, longphase, ...), and each haplotype is genotyped from its own reads.

- **Phase sets.** `HP` values only compare within one phase set (`PS` tag). Near a phase block boundary, a locus is genotyped with the phase set most of its tagged reads carry, and reads from another phase set count as untagged. Tagged reads without a `PS` keep their `HP`.
- **Too few tagged reads** (`UNPHASED_FALLBACK`). Where `HP=1` or `HP=2` has fewer than `--support` reads, typically in runs of homozygosity and gaps between phase blocks, all reads are split into two alleles as with `--unphased ward`. The genotype is then unphased (`0/1`, no `PS`).
- **Unusually many untagged reads** (`UNTAGGED_FALLBACK`). A locus is also split this way when its share of untagged reads is at least twice the sample's share (and 15 points above it), and at least `--support` untagged reads point to an allele longer than both phased ones. This is what an expansion looks like when its reads are clipped too short to be phased, as at C9orf72.
- A haplotype whose reads end in a clip at the repeat is reported as a half-call (`0|.`), see [Expansions longer than the reads](#expansions-longer-than-the-reads). A locus where both haplotypes have enough tagged reads, but too few of one span the repeat, stays a no-call.

### Unphased reads (`--unphased`)

With `--unphased`, STRdust splits the reads into at most two alleles before building the consensus:

| Strategy | Groups reads by | Strengths and weaknesses |
|---|---|---|
| `ward` | Ward clustering on a length-weighted Levenshtein distance, so mostly by length | Robust where alleles differ mainly in length, the common case. Can split one length-variable expansion over several length bins. |
| `dbscan` (experimental) | DBSCAN on k-mer composition, so by motif rather than length | Keeps a length-variable expansion together as one allele, but needs the two alleles to differ in composition. The two largest clusters become the alleles; the total is reported in `NCLUSTERS` (above 2 means a complex locus). |
| `both` (QC) | Both of the above | Reports the `ward` call, and raises `DISCORDANT_LENGTH` with the DBSCAN lengths in `DBSCAN_RB` where the two differ more than 2x on the longer allele. Flags liberally, as a worklist for review. |

Reads left out of both alleles that are much longer surface through `EXPANSION_OUTLIER`.

### How the repeat is read: `--mode`

| | `fast` (default) | `sensitive` |
|---|---|---|
| Method | Cuts the allele out of the existing alignment, by walking the CIGAR across the repeat | Realigns every read with minimap2 to a reference with the repeat removed; the unaligned part is the allele |
| Speed | 2,000 loci in 7 s of CPU | The same loci in 1,016 s |
| Accuracy (GIAB HG002, 50,000 loci, exact length) | 85.0% | 81.4% |
| Best at | Repeats the reads span | Reads whose alignment clipped or misplaced the repeat |

Details of `fast`:

- Aligners place a large insertion inconsistently, often tens of bases away from the annotated repeat. Insertions of at least 3 bases within `--fast-flank` bases of the interval therefore count towards the allele. Deletions need no such tolerance, since a deletion that belongs to the repeat overlaps the interval.
- A read is dropped when it does not span the locus, when its alignment is clipped within 100 bases of the repeat (the clipped bases may be the expansion), or when the repeat is deleted from it entirely. If that leaves a haplotype with too few reads, the locus falls back to `sensitive`.

### Fast reference check (`QUICKREF`)

Every read overlapping a locus is first checked from its CIGAR. If **all** reads show no net length difference (up to 3 bases with `--priority expanded`), the locus is called `0|0` straight away and flagged `QUICKREF`. This fires on about 4% of loci and is right about 99% of the time. `--alignment-all` turns it off.

### Choosing a genotype priority

`--priority` decides when an allele is reported as reference.

| `--priority` | An allele is reference when | Lengths (`RB`, `FRB`, `MRL`) |
|---|---|---|
| `sensitive` (default since v1.6.0) | its sequence is identical to the reference, so SNVs and interruptions in the repeat are reported | identical under these three |
| `balanced` | its length is within 2% of the reference | identical under these three |
| `precise` | its length is within 5% of the reference | identical under these three |
| `expanded` | all reads are within 3 bases of the reference length, checked before genotyping (see QUICKREF) | can differ: such loci get `RB`/`MRL` `0` and `SUP`/`SC` `.` |

On HG002 (ONT R10, phased, 42,402 loci, compared with the T2T Q100 assembly):

| `--priority` | exact length | exact sequence | exact sequence, VNTR |
|---|---|---|---|
| `sensitive` | 97.15% | 96.57% | 98.11% |
| `balanced` | 97.15% | 91.88% | 92.65% |

`balanced` and `precise` absorb small consensus errors, but also real SNVs in longer repeats. Use them if only length changes should count as variants. Since v1.6.0, two non-reference alleles are reported as one (`1|1`) only when their sequences are identical.

`expanded` changes which loci are genotyped: on 50,000 loci it skips genotyping at 18,078 loci instead of 2,059, cutting CPU by 15% with slightly better overall concordance. The price is resolution below about 3 bases (exact concordance for 1-10 bp variants drops from 57.4% to 52.0%); long expansions are unaffected. Use it when the question is "is there an expansion here" rather than "exactly how long is this allele".

These figures come from one sample and chemistry: the ordering should hold, the exact numbers may not.

### Memory use

With a CRAM, memory depends mostly on the number of threads, not on the size of the catalog. Each thread's CRAM reader keeps up to two chromosomes of the reference in memory (up to about 0.5 GB with GRCh38). Count on about **0.5 GB per thread with a CRAM** (8 GB for `-t 16`), plus the reads being genotyped. With a BAM, a thread uses a few tens of MB.

Measured on a 30x ONT CRAM: the 429,000 TRExplorer loci of chr1 peaked at 2.7 GB with `-t 4` and 7.4 GB with `-t 16`; the whole catalog (5.3 million loci) at 9.6 GB with `-t 16`. Memory did not grow with the number of loci.

STRdust uses jemalloc as its memory allocator. Without it, the static Linux binary uses musl's allocator, which lets only one thread allocate at a time: the chr1 run took 610 s with `-t 16` against 143 s with jemalloc. Building with `--no-default-features` falls back to the system allocator.

## Output

STRdust writes one VCF per sample, with the consensus sequence of each allele in `ALT`. The `ID` column holds the locus name when the catalog has one: `--pathogenic`, STRchive BED files (column 5, e.g. `HD_HTT`) and TRGT catalogs (`ID=` in column 4). Other BED files, such as adotto, give `.`.

### FORMAT fields

| Field | Content |
|---|---|
| `GT` | Genotype. `\|` only for reads phased by an external tool; clustered alleles are written `/` |
| `RB` | Length of each allele relative to the reference, in bases |
| `FRB` | Full length of each allele, in bases |
| `MRL` | Median read length of each allele, relative to the reference. More robust to a long tail of reads than `RB`; a difference between them points to a skewed read distribution |
| `SUP` | Supporting reads per allele |
| `SC` | Cost of aligning the consensus back to the graph of its reads; 0 is a perfect fit, higher points to sequencing errors or somatic variation |
| `MOT` | Repeat units of each allele, see [below](#repeat-units-mot-lps-lpsm) |
| `LPS`, `LPSM` | Longest pure segment of each allele and its unit, see [below](#repeat-units-mot-lps-lpsm) |
| `PS` | Phase set |

Two alleles whose consensus lengths differ by at most 2 bp, but whose median read lengths are equal, are reported as one. In ONT homopolymers and short repeats, a consensus easily runs a base longer or shorter than most of its reads, which would otherwise turn a homozygous locus into a 1-2 bp heterozygous call.

### INFO fields

| Field | Content |
|---|---|
| `END` | End of the repeat interval |
| `STDEV` | Standard deviation of the read lengths per allele |
| `SEQS` | Sequences of the individual reads (with `--somatic`) |
| `QUICKREF` | Called reference by the [fast reference check](#fast-reference-check-quickref) |
| `EXPANSION_OUTLIER` | At least 2 reads are more than 2x longer than the longer allele: a larger expansion missed by both alleles. Their sequences are in `OUTLIERS` |
| `IMPRECISE_LENGTH` | The reads of an allele vary widely in length (coefficient of variation above 0.2): compare `RB` with `MRL` and treat the length with caution |
| `UNSPANNED_EXPANSION`, `UNSPANNED_LEN` | Reads clipped at the repeat point to an allele longer than the reads, see [below](#expansions-longer-than-the-reads) |
| `UNPHASED_FALLBACK`, `UNTAGGED_FALLBACK` | Phased input, but this locus was split by clustering, see [Phased reads](#phased-reads-default) |
| `NCLUSTERS` | Number of DBSCAN clusters (`--unphased dbscan`) |
| `CLUSTERFAILURE` | No cluster could be formed from unphased reads; reported as homozygous |
| `DISCORDANT_LENGTH`, `DBSCAN_RB` | Ward and DBSCAN disagree (`--unphased both`) |

`EXPANSION_OUTLIER` and `IMPRECISE_LENGTH` are checked wherever reads are split by clustering. For `EXPANSION_OUTLIER`, a phased run also counts both haplotypes and untagged reads, which can carry a long allele that lost its tags.

### Repeat units: MOT, LPS, LPSM

`MOT` lists the repeat units of each allele as found in its own sequence, not taken from the catalog: at RFC1, for example, the benign `AAAAG` or the pathogenic `AAGGG`.

- Up to three units, strongest first, joined by `/`: a motif switch (`AAGGG/AAAAG`), interruptions (`CAG/CAA`), or a repeat of another period elsewhere in the allele (`CCTT/CT`).
- Periods from 1 to 100 are searched, and smaller periods are preferred over their multiples. Copies of a long unit that differ in a few bases, as in a VNTR, count as one unit.
- Codon repeats with a degenerate base, such as polyalanine's `GCN`, list their common codons (`GCC/GCT`).
- Units are written in the rotation of the reference repeat, so all alleles and samples at a locus agree. This depends on where the catalog interval starts, and may be `AGC` rather than `CAG` at HTT.
- `.` when no tandem repeat is found, which happens for about a quarter of the padded and often impure adotto intervals. Where a unit was found, it agreed with adotto's annotation for 74% of intervals.

`LPS` is the *longest pure segment*: the length in bases of the longest run of whole copies of one unit without any interruption. `LPSM` is that unit. Danzi et al. (bioRxiv 2025.01.06.631535) found it the strongest population-level predictor of pathogenic repeat loci. A single copy counts as a run, so for a VNTR whose copies all differ slightly, LPS is one or two copies long. ONT and HiFi data of the same sample gave the same LPS for 96-98% of alleles with a unit of 2 bp or more, but for only 43% of homopolymers: treat the LPS of a 1 bp unit from ONT data as approximate.

### Expansions longer than the reads

STRdust measures allele lengths only from reads that span the repeat. Reads that end in a clip of at least 100 bp within 100 bp of the repeat are the signature of an allele too long to span. When at least `--support` of them point to an allele the call does not contain, the locus gets `UNSPANNED_EXPANSION=<number of reads>` and `UNSPANNED_LEN=<median>,<max>` clip length, comparable to `FRB`. A clip is a lower bound: the median is a conservative size, and the maximum the tightest bound (but one stray clip can inflate it).

This happens in four situations:

| Situation | Reported as |
|---|---|
| No-call: no allele could be measured | The no-call with the flag, counting every clipped read |
| *Phased:* one haplotype has fewer than `--support` spanning reads, but clipped reads | `0\|.` or `1\|.`: the other haplotype is still called. The unresolved allele's `RB`, `FRB` and `MRL` are `.` |
| *Unphased:* all spanning reads form one cluster, and at least `--support` clips are more than 200 bp longer than it | `0/.` or `1/.` |
| Complete call, but at least `--support` reads clip more than 200 bp past their allele | The genotype with the flag: the called length is likely an underestimate, since reads that span a long expansion favour its shorter molecules |

A read split by the aligner at the repeat, whose supplementary alignment (`SA` tag) continues on the far side, did cross it: its allele length is estimated from the read bases between the two alignments instead, and it counts only if that is at least 100 bp longer than the reference.

A flagged locus is a candidate large expansion; longer reads or targeted sequencing are needed to size it. On HG002, unphased calls changed this way had mostly missed a second allele of several kb.

### How a record represents the repeat

A STRdust record describes one catalog interval, not a minimal variant:

- `POS`, `END` and `REF` always come from the catalog interval, so every sample gets the same coordinates and can be joined across a cohort.
- `REF` and `ALT` hold the **whole repeat sequence**. `bcftools norm` will realign most records and move them, breaking the join back to the catalog: compare with a truth set on unnormalised records, or normalise both sides.
- `ALT` can include bases just **outside** `[POS, END]`, because indels the aligner placed near the interval are counted. The length is right, but reconstructing haplotypes from `ALT` (`bcftools consensus`) can place those bases a few tens of bases off. Read lengths from `RB`, `FRB` and `MRL`.
- `GT` uses `|` only for reads phased by an external tool, together with `PS`. Clustered alleles (`--unphased`, or `UNPHASED_FALLBACK` loci) are written `1/2`, and so are `QUICKREF` loci (`0/0`), which never fetch reads.

### Example output

The header is left out; its fields are described above.

```text
#CHROM  POS     ID      REF     ALT     QUAL    FILTER  INFO    FORMAT  small-test-phased
chr7    153857298       .       ATGTGTCCTTAGAACTCAAAGGTTTTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCAGCATGTGTATATAAAATTGCTGGTGCTAG   ATGTGTCCTTAGAACTCAAAGGTTTTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCAGCATGTGTATATAAAATTGCTGGTGCTAG,ATGTGTCCTTAGAACTCAAAGGTTTTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCAGCATGTGTATATAAAATTGCTGGTGCTAG       .       .       END=153857390;STDEV=5,4 GT:RB:FRB:MRL:SUP:SC:MOT:LPS:LPSM:PS 1|2:-2,8:91,101:-2,6:12,7:0,0:TC,TC:36,46:TC,TC:153459686
chr7    154408769       .       TTTTTTTTTTTTCTGACCTTGAATCATTTATTTATAT   TTTTTTTTTTCTGACCTTGAATCATTTATTTATAT     .       .       IMPRECISE_LENGTH;END=154408805;STDEV=8,2        GT:RB:FRB:MRL:SUP:SC:MOT:LPS:LPSM:PS    1|1:-2,-2:35,35:-2,-2:16,9:0,0:.,.:.,.:.,.:154171673
```

## Tuning and hardcoded parameters

Maximising sensitivity for pathogenic expansions is a priority, and several heuristics behind it are **hardcoded constants** rather than options: an option is only worth having if users can tell how to tune it. Each is a documented constant in the source, and can be promoted to an option if cohort experience shows a need:

| Parameter | Value | Source | Tuning |
|---|---|---|---|
| `EXPANSION_OUTLIER` min reads / ratio | ≥ 2 reads, > 2x longer allele | `src/genotype.rs` | Lower for more sensitivity to few-read expansions, at the cost of more artifact flags |
| `IMPRECISE_LENGTH` length CV | > 0.2 | `src/consensus.rs` | Lower flags more loci; raise to flag only the most spread-out |
| `UNSPANNED_EXPANSION` minimum clip | ≥ 100 bp, within 100 bp of the repeat | `src/parse_bam.rs` | Lower to catch expansions only slightly longer than the reads, at the cost of flagging aligner clipping noise |
| `UNSPANNED_EXPANSION` margin | clip > called allele + 200 bp | `src/genotype.rs` | Lower to flag next to a called allele (and leave unphased second alleles unresolved) more readily, at the cost of turning correct homozygous expansion calls into half-calls |
| `DISCORDANT_LENGTH` ratio | > 2x longer allele | `src/genotype.rs` | Lower to surface smaller Ward/DBSCAN disagreements |
| DBSCAN radius (`eps`) | 0.4 | `src/phase_insertions.rs` | Smaller: more clusters and reads dropped to noise, can undercall length-variable expansions. Larger: can merge distinct alleles. Adjust in ±0.1 steps and watch `NCLUSTERS` |
| DBSCAN length weight | 0.3 | `src/phase_insertions.rs` | Lower: composition dominates. Higher: length matters more, behaving more like `ward` |
| `FLANK_MIN_INDEL` (`--mode fast`) | 3 bases | `src/parse_bam.rs` | Smallest flanking insertion counted towards the allele. Lower lets alignment noise move lengths; higher misses small boundary indels. 3 to 10 performed within noise |
| `CLIP_SEARCH` (`--mode fast`) | 100 bases | `src/parse_bam.rs` | How close a clip must be for a read to be dropped. Raising it sends more loci to `sensitive` (the safe direction); lowering it risks a reference-length allele for a read clipped through an expansion |

If you have a challenging repeat expansion where the defaults do not work well, we would be happy to work with you: please [open an issue](https://github.com/wdecoster/STRdust/issues) with details.

## Development

Contributor setup, the development workflow, testing (including the network-dependent `TEST_PATHOGENIC_NETWORK` / `TEST_PATHOGENIC_FULL` tests), code quality standards and CI are documented in [CONTRIBUTING.md](CONTRIBUTING.md).

## Citation

If you use this tool, please consider citing our [publication](https://genome.cshlp.org/content/early/2024/08/15/gr.279265.124).
