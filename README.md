# STRdust

STRdust is a tandem repeat genotyper for long reads (ONT and PacBio HiFi). It reports the length and sequence of each repeat allele in VCF format.

STRdust was developed while investigating the [pathogenic GOLGA8A repeat expansion](https://www.nature.com/articles/s41588-026-02537-7), and finding expansions remains its priority, including flagging those too long for the reads to span. It also measures ordinary repeats accurately: on 42,402 loci in HG002 (ONT R10, phased), 97.15% of calls had the exact length and 96.57% the exact sequence. The [living TR benchmark dashboard](https://wdecoster.github.io/gigabaseorgigabyte/trbench/) follows each new release of the tested genotypers on nanopore data; more measurements are in [docs/benchmarks.md](docs/benchmarks.md).

**Contents:** [Installation](#installation) · [Quick start](#quick-start) · [Catalogs](#catalogs) · [Choosing options](#choosing-options) · [Output](#output) · [Interpreting results](#interpreting-results) · [Arguments](#all-arguments) · [Further documentation](#further-documentation) · [Citation](#citation)

## Installation

For most users, the easiest option is a ready-to-use binary from the [releases](https://github.com/wdecoster/STRdust/releases). Put it in a directory on your `$PATH`, and make it executable with `chmod +x STRdust` if needed.

To build from source with cargo:

```bash
git clone https://github.com/wdecoster/STRdust.git
cd STRdust
cargo build --release
```

## Quick start

STRdust takes an indexed reference FASTA and an indexed BAM or CRAM (local path or URL). It writes the VCF to stdout and its log to stderr. Reads that cannot be read, as happens with remote files, are retried three times over about half a minute. If a locus still could not be genotyped, the other loci are written, but STRdust exits with status 1: the VCF is then incomplete.

```bash
# Reads phased with HP tags (WhatsHap, HiPhase, longphase, ...): the default
STRdust -R catalog.bed -t 8 reference.fa sample.cram | bgzip > sample.vcf.gz

# Reads not phased
STRdust -R catalog.bed -t 8 --unphased ward reference.fa sample.cram | bgzip > sample.vcf.gz

# Known pathogenic repeats (STRchive, GRCh38), with the sex chromosomes inferred from depth
STRdust --pathogenic --haploid infer reference.fa sample.cram | bgzip > sample.vcf.gz

# A single locus (1-based, inclusive)
STRdust -r chr7:154654404-154654432 reference.fa sample.cram
```

The `test_data` directory has a small example:

```bash
STRdust -r chr7:154654404-154654432 test_data/chr7.fa.gz test_data/small-test-phased.bam
```

## Catalogs

`-R` takes a BED file (plain or gzipped) with the repeat intervals in its first three columns, 0-based as usual for BED. Chromosome names must match the reference. Commonly used catalogs:

- [STRchive](https://github.com/dashnowlab/STRchive): the known disease loci. This is what `--pathogenic` uses.
- [adotto](https://github.com/ACEnglish/adotto): a genome-wide catalog, also used by the GIAB tandem repeat benchmark.
- [TRExplorer](https://github.com/broadinstitute/tandem-repeat-catalog): a genome-wide catalog of several million loci.

The VCF's `ID` column gets the locus name where the catalog has one: from column 5 in STRchive BED files (e.g. `HD_HTT`), or `ID=` in column 4 of TRGT catalogs. Otherwise it is `.`.

`--pathogenic` uses the catalog of the latest [STRchive release](https://github.com/dashnowlab/STRchive/releases), recorded in the VCF header as `##catalog=STRchive <release> (<url>), retrieved <date>`. STRdust checks GitHub for a new release at most once every 7 days, and caches the catalog under `$XDG_CACHE_HOME/strdust` (or `~/.cache/strdust`). Without internet access it uses the cached catalog, and without one it exits. For a cohort that should use exactly one catalog, download the BED of one release once and pass it with `-R`.

## Choosing options

- **Phased or not.** By default, reads are assigned to haplotypes by their `HP` tag. Loci where the tags give too few reads for a haplotype are split by clustering instead, and flagged ([details](docs/output.md#phased-input)). Without phasing, use `--unphased`:
  - `ward` is the general choice: it separates alleles mostly by length.
  - `dbscan` (experimental) separates alleles by motif composition, and keeps a length-variable expansion together.
  - `both` reports `ward`, and flags loci where `dbscan` disagrees more than 2x, as a worklist for review.
- **`--priority`** decides when an allele is reported as reference. It changes `GT`, not the lengths, except for `expanded`.
  - `sensitive` (default): only when its sequence equals the reference, so SNVs and interruptions inside the repeat are reported.
  - `balanced` / `precise`: when its length is within 2% / 5% of the reference. Use these if only length changes should count as variants.
  - `expanded`: loci whose reads are all within 3 bases of the reference length are called reference without genotyping. Faster, and fine for finding expansions, but it loses resolution below about 3 bases.
- **`--mode`** decides how the repeat is read from a read. `fast` (default) cuts it out of the existing alignment, and falls back to `sensitive` where reads clip near the repeat. `sensitive` realigns every read, which is over 100x slower. See [docs/methods.md](docs/methods.md#reading-the-repeat-from-a-read---mode).
- **`--haploid`**: for a male sample, `--haploid chrX,chrY`, or `--haploid infer` to decide from depth.
- **`-t`**: threads. With a CRAM, count on about 0.5 GB of memory per thread (8 GB for `-t 16`); with a BAM, much less. See [memory use](docs/benchmarks.md#memory-use).
- **`--support`** (default 3): reads needed per allele. `--support 1` calls more expansions with few reads, at the cost of more false calls.
- **`--mapq`** (default 10): lower it, down to 0, to keep ambiguously mapped reads in segmental duplications.

## Output

One VCF per sample. `POS`, `END` and `REF` come from the catalog interval, so every sample gets the same records; `ALT` holds the consensus sequence of each allele. Read the lengths from `RB`, `FRB` or `MRL`: `ALT` can include bases just outside the interval, and `bcftools norm` moves most records ([details](docs/output.md#how-a-record-represents-the-repeat)).

**FORMAT fields**

| Field | Content |
|---|---|
| `GT` | Genotype. `\|` when a phase set (`PS`) is known; `/` for alleles from clustering |
| `RB` | Length of each allele relative to the reference, in bases |
| `FRB` | Full length of each allele, in bases |
| `MRL` | Median read length of each allele, relative to the reference: more robust to a long tail of reads than `RB` |
| `SUP` | Supporting reads per allele |
| `SC` | Cost of aligning the consensus back to its reads; 0 is a perfect fit |
| `MOT` | Repeat units of each allele, found in its own sequence (e.g. `AAGGG` at RFC1): up to three, joined by `/` |
| `LPS`, `LPSM` | Longest pure segment of each allele, in bases, and its unit |
| `PS` | Phase set |

**INFO fields**

| Field | Content |
|---|---|
| `END` | End of the repeat interval |
| `STDEV` | Standard deviation of the read lengths per allele |
| `QUICKREF` | Called reference from the alignments alone, without genotyping |
| `EXPANSION_OUTLIER` | At least 2 reads are more than 2x longer than the longer allele |
| `OUTLIERS` | Sequences of the reads behind `EXPANSION_OUTLIER` |
| `IMPRECISE_LENGTH` | The reads of an allele vary widely in length (coefficient of variation above 0.2) |
| `UNSPANNED_EXPANSION` | Number of reads clipped at the repeat that point to an allele longer than the reads |
| `UNSPANNED_LEN` | Median and maximum length of those clips |
| `UNPHASED_FALLBACK`, `UNTAGGED_FALLBACK` | Phased input, but this locus was split by clustering |
| `NCLUSTERS` | Number of DBSCAN clusters (`--unphased dbscan`) |
| `CLUSTERFAILURE` | No cluster could be formed from unphased reads; reported as homozygous |
| `DISCORDANT_LENGTH`, `DBSCAN_RB` | Ward and DBSCAN disagree (`--unphased both`), with the DBSCAN lengths |
| `SEQS` | Sequences of the individual reads (with `--somatic`) |

Every field is described in full in [docs/output.md](docs/output.md). An example record, from the test command above:

```text
#CHROM  POS        ID  REF                            ALT                                INFO                     FORMAT                                small-test-phased
chr7    154654404  .   TCTTTCTTTCTTTCTTTCTTTCTTTCTTT  TCTATCTATC…TTTCTTT,TCTATCTATC…   END=154654432;STDEV=2,3  GT:RB:FRB:MRL:SUP:SC:MOT:LPS:LPSM:PS  1|2:52,48:81,77:52,46:10,11:0,2:TCCT/TCTT/TCTA,TCCT/TCTT/TCTA:40,40:TCCT,TCCT:154171673
```

(`QUAL` and `FILTER`, both `.`, and most of the `ALT` sequences left out.) Both alleles are about 50 bases longer than the reference (`RB` 52 and 48) and seen in 10 and 11 reads, with `TCCT` as their longest pure unit where the reference has `TCTT`.

## Interpreting results

- **A half-call (`0|.`, `1/.`) with `UNSPANNED_EXPANSION`:** one allele is longer than the reads that cover it. `UNSPANNED_LEN` gives a lower bound for its length: the median is conservative, the maximum can be inflated by one stray clip. Longer reads or targeted sequencing are needed to size it.
- **A no-call with `UNSPANNED_EXPANSION`:** no read spanned the locus, but clipped reads point to a long allele: a candidate expansion.
- **A complete call with `UNSPANNED_EXPANSION`:** reads clip more than 200 bp past the allele called for them, so the called length is likely an underestimate.
- **`EXPANSION_OUTLIER`:** a few reads carry a much longer allele than either one called. Inspect them (`OUTLIERS`); this can be a large or mosaic expansion.
- **`IMPRECISE_LENGTH`:** the allele's reads spread widely in length, as with somatic instability. Compare `RB` with `MRL`, and treat the length as approximate.
- **`DISCORDANT_LENGTH`:** the two clustering methods disagree; review the locus manually.
- **`UNPHASED_FALLBACK` / `UNTAGGED_FALLBACK`:** a valid call, but unphased. `UNTAGGED_FALLBACK` marks loci where unusually many untagged reads carry a long allele, as when an expansion's reads are clipped too short to be phased (e.g. at C9orf72).
- **`QUICKREF`:** every read matched the reference length: homozygous reference.
- **`LPS` of a 1 bp unit from ONT data:** approximate, because of ONT's homopolymer length errors.

## All arguments

Output of `STRdust -h` (v1.7.0), with some descriptions shortened; `STRdust --help` gives the full ones.

```text
Usage: STRdust [OPTIONS] <FASTA> <BAM>

Arguments:
  <FASTA>  reference genome
  <BAM>    BAM or CRAM file to call STRs in

Options:
  -r, --region <REGION>
          Region string to genotype expansion in (format: chr:start-end)
  -R, --region-file <REGION_FILE>
          Bed file with region(s) to genotype expansion(s) in
      --pathogenic
          Genotype the pathogenic STRs from STRchive
  -m, --minlen <MINLEN>
          Minimal length of an insertion at the repeat junction for it to count towards the allele (inclusive). Only used with --mode sensitive [default: 4]
  -s, --support <SUPPORT>
          minimal number of supporting reads per haplotype [default: 3]
      --priority <PRIORITY>
          What to prioritise when deciding whether an allele counts as reference [default: sensitive] [possible values: expanded, sensitive, balanced, precise]
      --mapq <MAPQ>
          Minimum mapping quality of a read to be used. Lower it (down to 0) to keep ambiguously mapped reads, which matters in segmental duplications [default: 10]
  -t, --threads <THREADS>
          Number of parallel threads to use [default: 1]
      --sample <SAMPLE>
          Sample name to use in VCF header, if not provided, the bam file name is used
      --somatic
          Print information on somatic variability
      --unphased <STRATEGY>
          Reads are not phased: split them into haplotypes with the given strategy [possible values: ward, dbscan, both]
      --min-haplotype-fraction <MIN_HAPLOTYPE_FRACTION>
          Minimum fraction of reads required for a cluster to be considered a haplotype (only with --unphased) [default: 0.1]
      --haploid <HAPLOID>
          comma-separated list of haploid (sex) chromosomes, or 'infer' to decide from the depth of chrX and chrY relative to the autosomes (takes seconds)
      --debug
          Debug mode
      --sorted
          Sort output by chrom, start and end
      --consensus-reads <CONSENSUS_READS>
          Max number of reads to use to generate consensus alt sequence [default: 20]
      --max-number-reads <MAX_NUMBER_READS>
          Max number of reads to extract per locus from the bam file for genotyping (use -1 for all reads) [default: 60]
      --max-locus <MAX_LOCUS>
          Maximum locus size to consider (intervals larger than this will be filtered out)
      --alignment-all
          Always use full alignment (disable fast reference check via CIGAR)
      --mode <MODE>
          How to recover the repeat sequence from a read [default: fast] [possible values: sensitive, fast]
      --fast-flank <FAST_FLANK>
          How far outside the annotated interval an insertion may sit and still count towards the allele with --mode fast [default: 20]
  -h, --help
          Print help (see more with '--help')
  -V, --version
          Print version
```

Fewer `--consensus-reads` is faster, but the consensus is then built from a random subset of reads, which may not represent the allele when its length varies somatically.

## Further documentation

- [docs/output.md](docs/output.md): every output field in detail, how phased input is handled, and how a record represents the repeat.
- [docs/methods.md](docs/methods.md): how alleles are recovered, clustered and checked, and how expansions longer than the reads are detected.
- [docs/benchmarks.md](docs/benchmarks.md): accuracy, speed and memory measurements.
- [docs/tuning.md](docs/tuning.md): hardcoded parameters, and what changing them would do.
- [CONTRIBUTING.md](CONTRIBUTING.md): development setup, tests and CI.

If you have a challenging repeat expansion where the defaults do not work well, we would be happy to work with you: please [open an issue](https://github.com/wdecoster/STRdust/issues) with details.

## Citation

If you use this tool, please consider citing our [publication](https://genome.cshlp.org/content/early/2024/08/15/gr.279265.124).
