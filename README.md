# STRdust

STRdust is a tandem repeat genotyper for long reads, returning the repeat length and sequence in VCF format. STRdust performs realignment of reads overlapping with a repeat locus to an artificial reference sequence from which the repeat was removed. STRdust was developed while investigating the [pathogenic GOLGA8A repeat expansion](https://www.nature.com/articles/s41588-026-02537-7), and as such was not primarily intended as a general-purpose tandem repeat genotyper. This is reflected by [a benchmark of repeat genotypers](https://www.biorxiv.org/content/10.64898/2026.02.28.708646v1), where STRdust v0.16.0 performs the best of the tested tools on the detection of pathogenic alleles, but less so in the nucleotide-level precision of repeat lengths without expansion.

## Usage

### Installation

Preferably, for most users, download a ready-to-use binary for your system to add directory on your $PATH from the [releases](https://github.com/wdecoster/STRdust/releases).  
You may have to change the file permissions to execute it with `chmod +x STRdust`

Alternatively, you can install the tool using cargo:

```bash
git clone https://github.com/wdecoster/STRdust.git
cd STRdust
cargo build --release
```

### Quick start examples

```bash
STRdust -r chr7:154654404-154654432 reference.fa sample.cram > sample.vcf
STRdust --pathogenic reference.fa sample.cram | bgzip > sample.vcf.gz
STRdust -R targets.bed --haploid chrX,chrY reference.fa male_sample.cram | bgzip > repeats.vcf.gz
STRdust --mode fast -R genome_wide_catalog.bed reference.fa sample.cram | bgzip > repeats.vcf.gz
```

The 'test_data' directory contains a small example dataset to test the tool:

```bash
STRdust -r chr7:154654404-154654432 test_data/chr7.fa.gz test_data/small-test-phased.bam > small-test-phased.vcf
```

### All arguments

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

## Notes

- BED files can be provided in plain text or gzipped format (`.bed` or `.bed.gz`)
- Lowering the number of consensus reads may lead to lesser accurate alternative allele sequences (selecting randomly from the reads), but may greatly improve speed. Note that in the case of somatic length variation, a small number of randomly selected reads may lead to a bias and not be representative of the true repeat length.
- Genotyping known pathogenic repeats with the `--pathogenic` flag will return a VCF with the pathogenic STRs from STRchive, but currently only for the GRCh38 reference.
- Without `--unphased`, reads are assigned to haplotypes by their `HP` tag (as written by WhatsHap, HiPhase, longphase, ...), and each haplotype is genotyped from its own reads.
  - `HP` values only compare within one phase set (the `PS` tag): `HP=1` in one phase block need not be the same haplotype as `HP=1` in the next. Near a phase block boundary, a locus is therefore genotyped with the phase set that most of its `HP`-tagged reads carry, and reads tagged in another phase set count as untagged. Tagged reads without a `PS` tag keep their `HP`, and secondary and supplementary alignments do not count towards choosing the phase set. A locus where both haplotypes have enough tagged reads, but too few of one span the repeat, stays a no-call.
  - Where `HP=1` or `HP=2` then has fewer than `--support` reads, typically in runs of homozygosity and gaps between phase blocks where the phaser had no heterozygous variants to tag reads with, the locus is genotyped from all reads, tagged and untagged, split into two alleles exactly as with `--unphased` (using `ward` clustering). Such loci were previously no-calls, however many untagged reads they had. Their genotype is unphased (`0/1`, no `PS`), and they carry the `UNPHASED_FALLBACK` INFO flag. A locus is also split this way when far more of its reads are untagged than is usual for the sample (at least twice the sample's share, measured before genotyping, and 15 points above it) and at least `--support` of the untagged reads point to an allele longer than both phased ones, clipped past them or more than twice the longer one. That is what an expansion looks like whose reads were clipped too short to be phased, as at C9orf72; such loci carry the `UNTAGGED_FALLBACK` flag. A haplotype whose reads end clipped at the repeat is the exception: that is still reported as a half-call (`0|.`, see `UNSPANNED_EXPANSION`).
- For unphased data (`--unphased`), STRdust splits the reads into (at most) two haplotypes before building consensus. Three strategies are available, chosen with the value of `--unphased`:
  - `ward`: hierarchical (Ward) clustering on a **length-weighted Levenshtein distance**. The distance is dominated by how much two reads differ in length, so reads are grouped primarily by length. Robust for the common case where alleles differ mainly in length, but it tends to fragment a single length-variable expansion across several length bins.
  - `dbscan` (experimental): DBSCAN on **length-invariant k-mer composition feature vectors**, i.e. it groups reads by their *sequence composition* (which motif they are made of) rather than primarily by length. This is the key difference from `ward`: two reads of the same motif cluster together even when their lengths differ a lot, so a length-variable expansion is kept together as one allele. The trade-off is that the reference and expanded alleles must differ in composition for DBSCAN to separate them. The two largest clusters become the haplotypes; remaining clusters and noise reads are left out of both alleles (any that are much longer surface through `EXPANSION_OUTLIER`), and the total number of clusters is reported in `NCLUSTERS` (so loci with `NCLUSTERS > 2`, i.e. complex/multi-population loci, can be flagged downstream). Its internal parameters (neighbourhood radius and length weight) are hardcoded — see [Tuning and hardcoded parameters](#tuning-and-hardcoded-parameters).
  - `both` (QC mode): report the `ward` call as usual, but additionally run `dbscan` and, when the two disagree by more than 2x on the longer allele, raise a `DISCORDANT_LENGTH` flag and report the DBSCAN allele lengths in `DBSCAN_RB`. This deliberately over-flags (it prioritises sensitivity) and is intended as a triage signal: a worklist of loci worth reviewing where the two orthogonal clustering approaches disagree. The reported genotype is unchanged from `ward`.
- STRdust uses a fast reference check (QUICKREF) to skip genotyping at loci that are clearly homozygous reference. Every read overlapping the locus is checked from its CIGAR, and the locus is called `0|0` immediately only if **all of them** show a net length difference within the tolerance for the chosen `--priority`: exactly zero by default, or up to 3 bases under `--priority expanded`. Such loci are marked with a `QUICKREF` flag in the INFO field. The criterion is deliberately strict: it fires on about 4% of loci but is right ~99% of the time when it does. Loosening it (padding the interval, or tolerating a few bases) was measured against a truth set and rejected — padding without a tolerance discards mostly-correct calls, and a tolerance buys coverage by reporting genuine 1-3 bp alleles as reference. To disable the check entirely and genotype every locus, use `--alignment-all`.

- `--mode` chooses how the repeat sequence of a read is recovered, trading sensitivity against speed.
  - `sensitive` builds an artificial reference with the repeat excised, re-aligns every read to it with minimap2, and takes the sequence that fails to align as the allele. It can recover an allele from a read whose original alignment clipped or misplaced the repeat, which is what large expansions look like. It is also expensive: re-aligning whole (tens of kb) reads is essentially the entire runtime.
  - `fast` (default) cuts the allele straight out of the alignment already in the BAM/CRAM, by walking the CIGAR from the repeat start to the repeat end. The slice contains the reference-matching repeat copies as well as any inserted bases, and is shortened by deletions, so it is the full repeat sequence as the read carries it - not only the inserted part. Everything downstream (haplotype splitting, consensus, VCF) is unchanged.
  - Aligners place a large insertion inconsistently, often tens of bases off the annotated repeat: at one locus tested the same ~900 bp insertion sits anywhere across a 30 bp stretch depending on the read. Insertions of at least 3 bases lying within `--fast-flank` bases of the interval therefore count towards the allele too. Deletions need no such tolerance - a deletion has a reference span, so one that belongs to the repeat overlaps the interval and is already reflected in the slice, while one lying entirely outside belongs to a neighbouring event and must not shorten the allele.
  - In `fast` mode a read is dropped when it does not span the locus, when its alignment clips within 100 bases of the repeat (the clipped bases may be the expansion the aligner gave up on), or when the repeat is deleted from it entirely. If that leaves a haplotype below what a call needs, the locus falls back to `sensitive`, which can still recover an allele from those reads. Over-dropping only costs time; under-dropping would cost a false reference call at exactly the loci that matter most.
  - On a 30x ONT genome, `fast` genotyped 2000 catalog loci in 7 s of CPU against 1016 s for `sensitive` (140x, and 284 MB against 643 MB peak memory). Per-haplotype median read lengths (`MRL`) are identical to `sensitive` at 56% of alleles and within 2 bp at 93%. Both modes have since been benchmarked against the GIAB HG002 tandem-repeat truth set over 50,000 adotto loci: `fast` is the more accurate of the two on allele length (85.0% vs 81.4% exact), including at long expansions, which is why it is now the default. `sensitive` remains available for cases where reads clip rather than span the repeat.

### Memory use

With a CRAM, memory use is set mostly by the number of threads rather than by the size of the catalog. Each thread has its own CRAM reader, and htslib keeps the reference sequence of the chromosome being decoded in memory, together with the previously used one, so a thread can hold up to two whole chromosomes: up to about 0.5 GB with GRCh38, whose largest chromosomes are about 250 Mb. Count on roughly 0.5 GB per thread with a CRAM (8 GB for `-t 16`) plus the reads being genotyped, which grow with coverage. A BAM needs no reference to decode, and a thread then uses a few tens of MB. On a 30x ONT CRAM, the 429,000 TRExplorer loci of chr1 peaked at 2.7 GB with `-t 4` and 7.4 GB with `-t 16`, and the 5.3 million loci of the whole catalog at 9.6 GB with `-t 16`; memory did not grow with the number of loci (it stayed at about 2.2 GB from 150,000 to 410,000 loci with `-t 4`), and the reference cache accounted for about 70% of the peak.

STRdust uses jemalloc as its memory allocator. The static Linux binary would otherwise use musl's allocator, which lets only one thread allocate at a time: the chr1 run above took 610 s with `-t 16` against 143 s with jemalloc, with identical output. On catalogs spread thinly over the genome the gain is smaller (with `-t 16`, 3:48 against 3:03 for the 50,000 GIAB tier-1 loci), since reading the CRAM then takes a larger share of the time. Building with `--no-default-features` falls back to the system allocator.

## Output format

STRdust produces a VCF file per sample. The consensus sequence is in the ALT field, with sequences from each read in the SEQS INFO field (when running with --somatic).
The ID column holds the locus name when the catalog provides one: `--pathogenic` and STRchive BED files (name in column 5, e.g. `HD_HTT`, `CANVAS_RFC1`) and TRGT catalogs (`ID=` in column 4). Other BED files, such as adotto, give `.`.
The FRB FORMAT field is the total repeat length, of the two alleles, in nucleotides. The RB field is the difference between the indidiual allele lengths and the reference length.
The MRL FORMAT field is the median read length per allele (relative to the reference). Because it is a median rather than the POA consensus length, it is more robust to a long tail of length-variable reads, and comparing it to RB highlights alleles whose consensus length is being pulled by a skewed read distribution.
Two alleles that only their consensus sets apart are reported as one: when the two consensus lengths differ by at most 2 bp while the median read lengths of the two read groups (haplotypes, or clusters with `--unphased`) are equal, both alleles get the consensus of that median length. In ONT homopolymers and short repeats a consensus easily runs a base longer or shorter than most of its reads, which otherwise turns a homozygous locus into a 1-2 bp heterozygous call.
The SC FORMAT field is the cost of aligning the consensus sequence back to the partial order graph built from the individual reads (lower is better, 0 is a perfect fit), which could be influenced by the presence of sequencing errors or somatic variation.
The MOT FORMAT field lists the repeat units of each allele, detected from the allele's own sequence (not taken from the catalog), so it shows what this sample carries: at RFC1, for example, the benign AAAAG or the pathogenic AAGGG. Per period from 1 to 100, STRdust finds the best-scoring stretch where the allele matches itself shifted by that period, which lets it see the repeat through flanking sequence in a padded catalog interval, and prefers smaller periods over their multiples. An allele can hold more than one unit, and up to three are reported, joined by `/` and strongest first: units of the same period that each cover at least a tenth of the stretch (a motif switch such as `AAGGG/AAAAG`, or interruptions such as `CAG/CAA`), and repeats of another period elsewhere in the allele (`CCTT/CT`). Copies of a long unit that differ in a few bases, as in a VNTR, count as one unit. Each unit is written in the rotation the reference repeat reads in, so both alleles and all samples at a locus use the same rotation (which, being set by where the catalog interval starts, may be AGC rather than CAG at HTT). Codon repeats with a degenerate base, such as polyalanine's GCN, list their common codons (`GCC/GCT`). MOT is `.` when no tandem repeat is found: in about a quarter of the adotto catalog's intervals on chr2, which are padded and often impure. Against the units annotated in adotto, the first unit (or a divisor of the annotated one, where the annotation is a multiple) agreed for 74% of the intervals where one was found.

The LPS and LPSM FORMAT fields give the *longest pure segment* of each allele, the measure that Danzi et al. (bioRxiv 2025.01.06.631535) found to be the strongest population-level predictor of pathogenic repeat loci. LPS is the length in bases of the longest run of consecutive copies of one unit with no interruption (flanks excluded, whole copies only), and LPSM is that unit (written like MOT, in the reference's rotation). A single copy counts as a run, so for a long unit such as a VNTR whose copies all differ slightly, LPS is the length of one or two copies. The units come from the same detection as MOT, but the segment itself is strict: a CAA in a CAG repeat, or an AGG in a CGG repeat, ends it, since interruptions are what LPS is meant to expose. Both are `.` when MOT is. Compared on one sample sequenced with both technologies (5,000 random adotto loci, about 8,300 alleles of the same length), ONT and HiFi gave an identical LPS for 96-98% of alleles with a unit of 2 bp or more (within 2 bp for 98%). Homopolymers are the exception: ONT's length errors make LPS identical for only 43% of them (within 1 bp for 82%), so treat the LPS of a 1 bp unit from ONT data as approximate.

Two locus-level quality flags are raised automatically when reads are split by clustering, i.e. with `--unphased` or at an `UNPHASED_FALLBACK` or `UNTAGGED_FALLBACK` locus (no extra options needed):

- `EXPANSION_OUTLIER`: at least 2 reads are more than 2x longer than the longer called allele. This catches a larger expansion that was missed by both alleles because its few reads fell to noise/outliers during clustering, or were dropped as length outliers when building the consensus. In a phased run the reads of both haplotypes count, and so do untagged reads, which can carry a long allele that lost its HP tags (only the untagged reads that look long from their CIGAR are extracted, so this costs next to nothing). The sequences of the reads behind the flag are reported in `OUTLIERS`. The thresholds (2 reads, 2x) are currently fixed; they were chosen to suppress single-read artifacts while still surfacing genuine multi-read expansions.
- `IMPRECISE_LENGTH`: a called allele's reads have a wide length spread (coefficient of variation, std_dev/mean, above 0.2). At such loci the underlying length distribution is continuous or long-tailed, so a single consensus length is not a faithful summary — compare RB and MRL, and treat the call with caution. The 0.2 threshold is currently fixed.

One locus-level flag concerns expansions longer than the reads, in every mode:

- `UNSPANNED_EXPANSION=<n>`: `n` reads end in a clip of at least 100 bp within 100 bp of the repeat (the signature of an allele too long for them to span) and point to an allele the call does not contain. Raised once there are at least `--support` such reads, which happens in three cases: the locus is a no-call (`n` counts every clipped read); an allele is left unresolved (below); or the clips are more than 200 bp longer than the allele called for their reads (for untagged or clustered reads: the longer called allele), so that allele is likely too short. Clips next to an allele that spanning reads already measured, as at most expansions some reads can span, raise no flag. A read the aligner split at the repeat, whose supplementary alignment (`SA` tag) resumes on the far side, did cross it: instead of its clip, its allele length is estimated from the read bases between the two alignments, and it counts only if that is at least 100 bp longer than the reference. STRdust only measures allele lengths from reads that span the repeat, so the clips change the call only where those are missing:
  - *Phased input*: a haplotype with fewer than `--support` spanning reads but with clipped reads is reported unresolved, and the other haplotype is still called: `0|.` or `1|.`, rather than a no-call for both. The unresolved allele's `RB`, `FRB` and `MRL` are `.`; its `SUP` is the number of spanning reads it had.
  - *`--unphased`*: when all spanning reads form a single cluster, a second allele is reported unresolved (`0/.`, `1/.`) only if at least `--support` clips are more than 200 bp longer than the called allele. Shorter clips come from reads that did not span the called allele itself, as at a homozygous expansion, and leave a homozygous call in place. The unresolved allele's `SUP` is the number of such long clips.
  - *A complete call with the flag* (e.g. `0|1`): enough reads spanned the repeat to size every allele, but at least `--support` reads clip more than 200 bp past the allele called for them. The reads that span a long expansion are biased towards its shorter molecules (e.g. with somatic instability), so the called length is likely an underestimate.

  The flag comes with `UNSPANNED_LEN=<median>,<max>`: the median and maximum length of the clips it counts, in bases, comparable to `FRB`. A clip only covers the part of the allele its read reached, so it is a lower bound on that allele's length: the median is a conservative size, the maximum the tightest bound (a single stray clip, e.g. from a nearby structural variant, can inflate it). For a read split at the repeat, the value is its allele estimate instead.

  A flagged locus is a candidate large expansion: an unresolved allele is longer than the reads that cover it, and longer reads (or targeted sequencing) are needed to size it. In testing on HG002, unphased calls changed this way had mostly missed a second allele of several kb.

Example output:

```text
(header cropped for brevity)
##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the repeat interval">
##INFO=<ID=STDEV,Number=2,Type=Integer,Description="Standard deviation of the repeat length">
##INFO=<ID=SEQS,Number=1,Type=String,Description="Sequences supporting the two alleles">
##INFO=<ID=OUTLIERS,Number=1,Type=String,Description="Sequences of the reads behind EXPANSION_OUTLIER, more than 2x longer than the longer called allele">
##INFO=<ID=NCLUSTERS,Number=1,Type=Integer,Description="Number of read clusters found by the DBSCAN phasing strategy (>2 indicates a complex multi-population locus)">
##INFO=<ID=CLUSTERFAILURE,Number=0,Type=Flag,Description="If unphased input failed to form any haplotype cluster (reported as homozygous)">
##INFO=<ID=EXPANSION_OUTLIER,Number=0,Type=Flag,Description="At least 2 reads are more than 2x longer than the longer called allele, suggesting a larger expansion missed by both alleles. In a phased run the reads of both haplotypes and the untagged reads are counted">
##INFO=<ID=IMPRECISE_LENGTH,Number=0,Type=Flag,Description="A called allele has a wide read-length spread (coefficient of variation > 0.2); the reported consensus length may not be representative">
##INFO=<ID=UNSPANNED_EXPANSION,Number=1,Type=Integer,Description="Number of reads ending in a large clip at the repeat that point to an allele the call does not contain: at a no-call, at an allele reported unresolved (e.g. 0|.) for lack of spanning reads, or more than 200 bp past the allele called for them, which is then likely too short">
##INFO=<ID=UNSPANNED_LEN,Number=2,Type=Integer,Description="With UNSPANNED_EXPANSION: median and maximum length of the clips it counts, in bases, comparable to FRB. A clip is a lower bound on the length of the allele its read did not span: the median is a conservative size, the maximum the tightest bound, which a single stray clip can inflate">
##INFO=<ID=UNTAGGED_FALLBACK,Number=0,Type=Flag,Description="Phased input, but far more reads than the sample average carry no HP tag here and they point to an allele longer than both phased ones, as when an expansion's reads are clipped too short to be phased: all reads were split by clustering as with --unphased, so the genotype is unphased">
##INFO=<ID=UNPHASED_FALLBACK,Number=0,Type=Flag,Description="Phased input, but the HP tags at this locus could not give both haplotypes --support reads (counting only the phase set most tagged reads carry): all reads, tagged and untagged, were split by clustering as with --unphased, so the genotype is unphased">
##INFO=<ID=DISCORDANT_LENGTH,Number=0,Type=Flag,Description="With --phasing both: the reported Ward call and the DBSCAN call differ by more than 2x on the longer allele; see DBSCAN_RB (QC only, fires liberally)">
##INFO=<ID=DBSCAN_RB,Number=2,Type=Integer,Description="With --phasing both: DBSCAN allele lengths relative to reference, reported when DISCORDANT_LENGTH is set">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=RB,Number=2,Type=Integer,Description="Repeat length of the two alleles in bases relative to reference">
##FORMAT=<ID=FRB,Number=2,Type=Integer,Description="Full repeat length of the two alleles in bases">
##FORMAT=<ID=MRL,Number=2,Type=Integer,Description="Median read length of the two alleles' clusters in bases relative to reference, robust to a long length tail">
##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set identifier">
##FORMAT=<ID=SUP,Number=2,Type=Integer,Description="Read support per allele">
##FORMAT=<ID=SC,Number=2,Type=Integer,Description="Cost of aligning the consensus back to its read graph per allele, lower is better">
##FORMAT=<ID=MOT,Number=.,Type=String,Description="Repeat units of each allele, detected from its sequence rather than taken from the catalog: up to three joined by '/', strongest first">
##FORMAT=<ID=LPS,Number=.,Type=Integer,Description="Longest pure segment per allele in bases: the longest run of consecutive copies of one repeat unit without interruption, flanks excluded">
##FORMAT=<ID=LPSM,Number=.,Type=String,Description="Repeat unit of the longest pure segment of each allele">
#CHROM  POS     ID      REF     ALT     QUAL    FILTER  INFO    FORMAT  small-test-phased
chr7    153857298       .       ATGTGTCCTTAGAACTCAAAGGTTTTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCAGCATGTGTATATAAAATTGCTGGTGCTAG   ATGTGTCCTTAGAACTCAAAGGTTTTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCAGCATGTGTATATAAAATTGCTGGTGCTAG,ATGTGTCCTTAGAACTCAAAGGTTTTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCAGCATGTGTATATAAAATTGCTGGTGCTAG       .       .       END=153857390;STDEV=5,4 GT:RB:FRB:MRL:SUP:SC:MOT:LPS:LPSM:PS 1|2:-2,8:91,101:-2,6:12,7:0,0:TC,TC:36,46:TC,TC:153459686
chr7    154408769       .       TTTTTTTTTTTTCTGACCTTGAATCATTTATTTATAT   TTTTTTTTTTCTGACCTTGAATCATTTATTTATAT     .       .       IMPRECISE_LENGTH;END=154408805;STDEV=8,2        GT:RB:FRB:MRL:SUP:SC:MOT:LPS:LPSM:PS    1|1:-2,-2:35,35:-2,-2:16,9:0,0:.,.:.,.:.,.:154171673
```

### How a record represents the repeat

A STRdust record describes one catalog interval, not a minimal variant:

- `POS`, `END` and `REF` always come from the target interval, never from the reads. The
  same BED entry therefore yields the same coordinates and the same `REF` in every sample,
  which is what makes records joinable across a cohort.
- `REF` and `ALT` carry the **whole repeat sequence**, not a parsimonious left-aligned
  allele. This is the usual convention among tandem repeat callers, but it means
  `bcftools norm` will realign most records and move their positions, breaking any join
  back to the catalog. Compare STRdust output against a truth set on the *unnormalised*
  records, or normalise both sides.
- `ALT` may describe bases lying just **outside** `[POS, END]`. Both modes deliberately
  count indels the aligner placed near, but not inside, the annotated interval, because
  repeat boundaries in a catalog rarely agree with where an aligner puts an indel (see
  `--mode` above). The allele *length* is right, but the record is not a strict
  "replace `REF` at these coordinates with `ALT`" statement, so reconstructing a haplotype
  from it (`bcftools consensus`) can place those bases up to a few tens of bases off.
  Read the lengths from `RB`, `FRB` and `MRL` rather than reconstructing from `ALT`.
- `GT` uses `|` only when the input reads were phased by an external tool, which is also
  when `PS` is reported. Alleles obtained by clustering unphased reads are written `1/2`,
  in a phased run too at loci flagged `UNPHASED_FALLBACK`:
  they are two alleles of one genotype, with no phase relationship to anything else. One
  consequence is that a phased run mixes separators - loci called through the QUICKREF
  path never fetch reads, so they carry no phase set and are written `0/0`. Those loci are
  homozygous reference, where phase carries no information either way.

## Tuning and hardcoded parameters

STRdust was developed while investigating the [pathogenic GOLGA8A repeat expansion](https://www.nature.com/articles/s41588-026-02537-7), and a [benchmark of repeat genotypers](https://www.biorxiv.org/content/10.64898/2026.02.28.708646v1) found it to be the most sensitive of the tested tools for detecting actual pathogenic expansions. Maximising that sensitivity is a priority, and several of the heuristics that support it are intentionally kept as **hardcoded constants** rather than command-line arguments. A parameter is only worth exposing if a user can tell how to tune it, and exposing all of these would inflate the option list without helping most users. Each is defined as a documented constant in the source so it can be changed (and promoted to a CLI argument) if real cohort experience shows a need:

| Parameter | Value | Where (source) | Tuning intuition |
|---|---|---|---|
| `EXPANSION_OUTLIER` min reads / ratio | ≥ 2 reads, > 2x longer allele | `src/genotype.rs` | lower either for more sensitivity to few-read / single-read expansions, at the cost of more artifact flags |
| `IMPRECISE_LENGTH` length CV | > 0.2 | `src/consensus.rs` | lower flags more loci as length-imprecise; raise to flag only the most spread-out |
| `UNSPANNED_EXPANSION` minimum clip | ≥ 100 bp, within 100 bp of the repeat | `src/parse_bam.rs` | lower to catch expansions only slightly longer than the reads, at the cost of flagging aligner clipping noise |
| `UNSPANNED_EXPANSION` margin | clip > called allele + 200 bp | `src/genotype.rs` | for raising the flag next to a called allele, and with `--unphased` for leaving a second allele unresolved; lower to do both more readily, at the cost of flagging calls that are complete and turning correct homozygous expansion calls into half-calls |
| `DISCORDANT_LENGTH` ratio (`--phasing both`) | > 2x longer allele | `src/genotype.rs` | lower to surface smaller Ward/DBSCAN disagreements for QC review |
| DBSCAN neighbourhood radius (`eps`) | 0.4 | `src/phase_insertions.rs` | smaller = tighter/more clusters (more splitting, more reads dropped to noise → can undercall length-variable expansions); larger = looser clusters that can merge distinct alleles. Adjust in ±0.1 steps and watch `NCLUSTERS` |
| DBSCAN length weight | 0.3 | `src/phase_insertions.rs` | lower = composition dominates (keeps length-variable expansions together); higher = length matters more (separates same-motif alleles that differ only in length, behaving more like `ward`) |
| `FLANK_MIN_INDEL` (`--mode fast`) | 3 bases | `src/parse_bam.rs` | smallest insertion in the flank that counts towards the allele. Lower it and single-base alignment noise beside the locus starts moving allele lengths; raise it and small repeat-boundary indels are missed. Weakly determined — anything from 3 to 10 performed within noise on the sample tested |
| `CLIP_SEARCH` (`--mode fast`) | 100 bases | `src/parse_bam.rs` | how close a clipped alignment end has to be before the read is considered untrustworthy and dropped. Raising it drops more reads and sends more loci to `sensitive`, which is the safe direction; lowering it risks reporting a reference-length allele for a read that clipped through an expansion |

If you have a specifically challenging repeat expansion where the defaults do not work well, we would be happy to work with you — please [open an issue](https://github.com/wdecoster/STRdust/issues) with details.

## Development

Contributor setup, the development workflow, testing (including the
network-dependent `TEST_PATHOGENIC_NETWORK` / `TEST_PATHOGENIC_FULL` tests), code
quality standards, and CI are documented in [CONTRIBUTING.md](CONTRIBUTING.md).

## CITATION

If you use this tool, please consider citing our [publication](https://genome.cshlp.org/content/early/2024/08/15/gr.279265.124).


## Choosing a genotype priority

`--priority` decides what to optimise when reporting an allele as reference or as a variant.

For `sensitive`, `balanced` and `precise` it affects **only the emitted genotype (`GT`)** —
the measured allele lengths in `RB`, `FRB` and `MRL` are byte-identical under all three, so
if you work from the lengths rather than the genotype these change nothing for you.
`expanded` is different in kind and is described below.

`sensitive` (the default since v1.6.0) reports an allele as reference only when its
sequence is identical to the reference, so SNVs and interruptions inside the repeat appear in
`GT` and `ALT`. `balanced` reports alleles within 2% of the reference length as reference, and
`precise` within 5%: they absorb small consensus errors, but also real SNVs in longer repeats,
whose allele is then written as the reference sequence.

Measured on HG002 (ONT R10, one flow cell, phased, 42,402 loci of the TR benchmark catalog) against
allele sequences from the T2T Q100 assembly:

| `--priority` | exact length | exact sequence | exact sequence, VNTR |
|---|---|---|---|
| `sensitive` (default) | 97.15% | 96.57% | 98.11% |
| `balanced` (default before v1.6.0) | 97.15% | 91.88% | 92.65% |

Lengths are the same under both. Of the 35,749 loci where both haplotypes equal the
reference, 33 gained a false variant from consensus noise under `sensitive`, against about
2,000 loci where a real variant was no longer dropped. Since v1.6.0 two non-reference alleles
are also reported as one (`1|1`) only when their sequences are identical; before, alleles
within 5% edit distance were merged and the second allele's own sequence was dropped.

`expanded` is the fourth setting and differs in kind from the other three: it **changes
which loci are genotyped**, not just how the result is labelled. Loci whose reads all look
near-reference within 3 bases are reported as reference without being genotyped at all. On
50,000 loci that fires on 18,078 loci instead of 2,059 and cuts CPU by 15%, while slightly
*improving* overall concordance — a locus answered cheaply is one that full genotyping does
not get to answer wrongly. The price is resolution below ~3 bases: exact concordance at loci
whose true allele differs by 1-10 bp falls from 57.4% to 52.0%. Long expansions are
unaffected. At those loci `RB` and `MRL` are `0` and `SUP`/`SC` are `.`: the zero is a real finding — the
check established that every read matches the reference length — while the dots record that
no consensus was built. Unlike the other three settings this one does change the reported
lengths — often by supplying them where the consensus path would have produced none at all,
since a locus the check answers is a locus that is never left as a no-call. Use it when the
question is "is there an expansion here", not "exactly how long is this allele".

Use `balanced` or `precise` if only length changes should count as variants and a SNV inside
a repeat should be reported as reference; the lengths in `RB`, `FRB` and `MRL` are the same
either way.

These figures are from one sample and one chemistry; the ordering should carry over, the
absolute numbers should not be quoted as universal. They also describe *genotype* calls, not
detection of long expansions, which is far less sensitive to this setting.
