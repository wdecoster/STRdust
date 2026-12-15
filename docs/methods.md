# How STRdust works

For each catalog interval, STRdust collects the reads that overlap it, recovers the repeat sequence each read carries, assigns the reads to two haplotypes (from `HP` tags, or by clustering), and builds a consensus per haplotype with partial order alignment. Measurements behind the choices below are in [benchmarks.md](benchmarks.md); the constants are listed in [tuning.md](tuning.md).

## Fast reference check (`QUICKREF`)

Before genotyping, every read overlapping the locus is checked from its CIGAR. The locus is called `0/0` immediately only if **all** of them show a net length difference within the tolerance of the chosen `--priority`: exactly zero by default, or up to 3 bases with `--priority expanded`. Such loci are flagged `QUICKREF`.

The criterion is deliberately strict: it fires on about 4% of loci, but is right about 99% of the time when it does. Loosening it (padding the interval, or tolerating a few bases) was measured against a truth set and rejected: padding without a tolerance discards mostly-correct calls, and a tolerance buys coverage by reporting genuine 1-3 bp alleles as reference. `--alignment-all` turns the check off, so every locus is genotyped.

## Reading the repeat from a read: `--mode`

`--mode` chooses how the repeat sequence of a read is recovered, trading sensitivity against speed.

- **`sensitive`** builds an artificial reference with the repeat removed, realigns every read to it with minimap2, and takes the sequence that fails to align as the allele. It can recover an allele from a read whose original alignment clipped or misplaced the repeat, which is what large expansions look like. It is also expensive: realigning whole reads of tens of kb is essentially the entire runtime. `--minlen` applies only here: the minimal length of an insertion at the junction for it to count towards the allele.
- **`fast`** (default) cuts the allele straight out of the alignment already in the BAM/CRAM, by walking the CIGAR from the repeat start to the repeat end. The slice contains the reference-matching repeat copies as well as any inserted bases, and is shortened by deletions, so it is the full repeat sequence as the read carries it, not only the inserted part. Everything downstream (haplotype assignment, consensus, VCF) is the same.

Details of `fast`:

- Aligners place a large insertion inconsistently, often tens of bases off the annotated repeat: at one locus tested, the same ~900 bp insertion sits anywhere across a 30 bp stretch depending on the read. Insertions of at least 3 bases lying within `--fast-flank` bases of the interval therefore count towards the allele too. Deletions need no such tolerance: a deletion has a reference span, so one that belongs to the repeat overlaps the interval and is already in the slice, while one lying entirely outside belongs to a neighbouring event and must not shorten the allele.
- A read is dropped when it does not span the locus, when its alignment is clipped within 100 bases of the repeat (the clipped bases may be the expansion the aligner gave up on), or when the repeat is deleted from it entirely. If that leaves a haplotype below what a call needs, the locus falls back to `sensitive`, which can still recover an allele from those reads. Over-dropping only costs time; under-dropping would cost a false reference call at exactly the loci that matter most.

## Splitting unphased reads: `--unphased`

With `--unphased`, or at `UNPHASED_FALLBACK` / `UNTAGGED_FALLBACK` loci of a phased run, reads are split into at most two alleles before the consensus is built. Clusters with less than `--min-haplotype-fraction` of the reads (default 0.1) do not become an allele.

| Strategy | Groups reads by | Strengths and weaknesses |
|---|---|---|
| `ward` | Hierarchical (Ward) clustering on a length-weighted Levenshtein distance. The distance is dominated by how much two reads differ in length, so reads are grouped mainly by length | Robust where alleles differ mainly in length, the common case. Tends to split one length-variable expansion over several length bins |
| `dbscan` (experimental) | DBSCAN on length-invariant k-mer composition vectors, i.e. by which motif the reads are made of | Two reads of the same motif cluster together even when their lengths differ a lot, so a length-variable expansion stays one allele. The two alleles must differ in composition to be separated. The two largest clusters become the alleles; other clusters and noise reads are left out (much longer ones surface through `EXPANSION_OUTLIER`), and the total is reported in `NCLUSTERS` |
| `both` (QC) | Both | Reports the `ward` call, and additionally runs `dbscan`. Where the two differ by more than 2x on the longer allele, raises `DISCORDANT_LENGTH` and reports the DBSCAN lengths in `DBSCAN_RB`. This deliberately over-flags: a worklist of loci where two orthogonal approaches disagree |

The DBSCAN radius and length weight are hardcoded ([tuning.md](tuning.md)).

## Expansions longer than the reads

STRdust measures allele lengths only from reads that span the repeat. A read that ends in a clip of at least 100 bp within 100 bp of the repeat carries the signature of an allele too long for it to span. When at least `--support` such reads point to an allele the call does not contain, the locus gets `UNSPANNED_EXPANSION=<n>` with `UNSPANNED_LEN=<median>,<max>`.

| Situation | Reported as | `n` counts |
|---|---|---|
| No-call | The no-call with the flag | Every clipped read |
| *Phased:* one haplotype has fewer than `--support` spanning reads, but at least `--support` reads clipped at the repeat | `0\|.` or `1\|.`: the other haplotype is still called. The unresolved allele's `RB`, `FRB` and `MRL` are `.`, its `SUP` the number of spanning reads it had | That haplotype's clipped reads |
| *Unphased:* all spanning reads form one cluster, and at least `--support` clips are more than 200 bp longer than the called allele | `0/.` or `1/.`. The unresolved allele's `SUP` is the number of such long clips | The long clips |
| A complete call, but at least `--support` reads clip more than 200 bp past the allele called for them (for untagged or clustered reads: the longer allele) | The genotype with the flag | Those clips |

Clips next to an allele that spanning reads already measured, as at most expansions some reads can span, raise no flag. With `--unphased`, shorter clips come from reads that did not span the called allele itself, as at a homozygous expansion, and leave a homozygous call in place. In the last case, the reads that span a long expansion are biased towards its shorter molecules (e.g. with somatic instability), so the called length is likely an underestimate.

A read the aligner split at the repeat, whose supplementary alignment (`SA` tag) resumes on the far side, did cross it. Instead of its clip, its allele length is estimated from the read bases between the two alignments, and it counts only if that is at least 100 bp longer than the reference.

`UNSPANNED_LEN` gives the median and maximum length of the clips, in bases, comparable to `FRB` (for a split read, its allele estimate). A clip only covers the part of the allele its read reached, so it is a lower bound on the allele's length: the median is a conservative size, the maximum the tightest bound, but a single stray clip (e.g. from a nearby structural variant) can inflate it.

A flagged locus is a candidate large expansion: an unresolved allele is longer than the reads that cover it, and longer reads (or targeted sequencing) are needed to size it. In testing on HG002, unphased calls changed this way had mostly missed a second allele of several kb.
