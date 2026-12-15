# STRdust output in detail

The [README](../README.md#output) lists every field in one line. This page describes them in full.

## Phased input

Without `--unphased`, reads are assigned to haplotypes by their `HP` tag (as written by WhatsHap, HiPhase, longphase, ...), and each haplotype is genotyped from its own reads.

- **Phase sets.** `HP` values only compare within one phase set (the `PS` tag): `HP=1` in one phase block need not be the same haplotype as `HP=1` in the next. Near a phase block boundary, a locus is genotyped with the phase set that most of its `HP`-tagged reads carry, and reads tagged in another phase set count as untagged. Tagged reads without a `PS` tag keep their `HP`. Secondary and supplementary alignments do not count towards choosing the phase set.
- **Too few tagged reads: `UNPHASED_FALLBACK`.** Where `HP=1` or `HP=2` has fewer than `--support` reads, typically in runs of homozygosity and gaps between phase blocks where the phaser had no heterozygous variants, the locus is genotyped from all reads, tagged and untagged, split into two alleles as with `--unphased ward`. The genotype is unphased (`0/1`, no `PS`).
- **Unusually many untagged reads: `UNTAGGED_FALLBACK`.** A locus is also split this way when far more of its reads are untagged than is usual for the sample (at least twice the sample's share, measured before genotyping, and 15 percentage points above it), and at least `--support` of the untagged reads point to an allele longer than both phased ones: clipped past them, or more than twice the longer one. That is what an expansion looks like when its reads were clipped too short to be phased, as at C9orf72.
- **Enough tagged reads, too few spanning the repeat.** Each haplotype needs `--support` reads that span the repeat. When only one haplotype falls short, and at least `--support` of its reads end in a clip at the repeat, the other haplotype is still called and the short one is reported unresolved: a half-call such as `0|.` (see [expansions longer than the reads](methods.md#expansions-longer-than-the-reads)). Otherwise the locus is a no-call. This takes precedence over `UNTAGGED_FALLBACK`.

## FORMAT fields

- **`GT`**: the genotype. The separator is `|` when the record has a phase set (`PS`), which is when the reads were phased by an external tool. Alleles from clustering unphased reads (`--unphased`, or at `UNPHASED_FALLBACK` / `UNTAGGED_FALLBACK` loci) are written `1/2`: they are two alleles of one genotype, with no phase relationship to anything else. `QUICKREF` loci never fetch reads, so they carry no phase set either and are written `0/0`. A phased run therefore mixes separators.
- **`RB`**: the length of each allele minus the reference length, in bases.
- **`FRB`**: the full length of each allele, in bases.
- **`MRL`**: the median read length of each allele, relative to the reference. Because it is a median rather than the consensus length, it is more robust to a long tail of length-variable reads. A difference between `RB` and `MRL` highlights alleles whose consensus is pulled by a skewed read distribution.
- **`SUP`**: the number of reads supporting each allele. For an unresolved allele (`.`), the number of spanning reads it had.
- **`SC`**: the cost of aligning the consensus back to the partial order graph built from its reads. Lower is better, 0 is a perfect fit; sequencing errors and somatic variation raise it.
- **`MOT`**, **`LPS`**, **`LPSM`**: see [repeat units](#repeat-units-mot-lps-lpsm).
- **`PS`**: the phase set.

Two alleles that only their consensus sets apart are reported as one: when the two consensus lengths differ by at most 2 bp while the median read lengths of the two read groups are equal, both alleles get the consensus of that median length. In ONT homopolymers and short repeats, a consensus easily runs a base longer or shorter than most of its reads, which would otherwise turn a homozygous locus into a 1-2 bp heterozygous call. Two non-reference alleles are reported as one (`1|1`) only when their sequences are identical.

## INFO fields

- **`END`**: end of the repeat interval.
- **`STDEV`**: standard deviation of the read lengths of each allele.
- **`SEQS`** (with `--somatic`): the sequences of the individual reads of both alleles.
- **`QUICKREF`**: the locus was called homozygous reference from the alignments alone ([how](methods.md#fast-reference-check-quickref)).
- **`EXPANSION_OUTLIER`** and **`OUTLIERS`**: at least 2 reads are more than 2x longer than the longer called allele. This catches a larger expansion missed by both alleles because its few reads were left out during clustering, or dropped as length outliers when building the consensus. In a phased run, the reads of both haplotypes count, and so do untagged reads, which can carry a long allele that lost its `HP` tags (only untagged reads that look long from their CIGAR are extracted, so this costs next to nothing). The sequences of the reads behind the flag are in `OUTLIERS`.
- **`IMPRECISE_LENGTH`**: a called allele's reads have a coefficient of variation (standard deviation / mean) of their length above 0.2. The underlying length distribution is then continuous or long-tailed, so a single consensus length is not a faithful summary: compare `RB` with `MRL`, and treat the call with caution.
- **`UNSPANNED_EXPANSION`** and **`UNSPANNED_LEN`**: reads clipped at the repeat point to an allele the call does not contain ([details](methods.md#expansions-longer-than-the-reads)).
- **`UNPHASED_FALLBACK`**, **`UNTAGGED_FALLBACK`**: see [phased input](#phased-input).
- **`NCLUSTERS`** (`--unphased dbscan`): the number of clusters DBSCAN found. More than 2 indicates a complex locus with several read populations.
- **`CLUSTERFAILURE`**: unphased reads failed to form any cluster; the locus is reported as homozygous.
- **`DISCORDANT_LENGTH`** and **`DBSCAN_RB`** (`--unphased both`): the Ward and DBSCAN calls differ by more than 2x on the longer allele; `DBSCAN_RB` holds the DBSCAN allele lengths. This flags liberally, as a QC worklist.
- **`TIME`** (with `--debug`): CPU time spent on the locus.

`EXPANSION_OUTLIER` and `IMPRECISE_LENGTH` are checked wherever reads are split by clustering (with `--unphased`, or at `UNPHASED_FALLBACK` / `UNTAGGED_FALLBACK` loci) as well as for phased haplotypes.

## Repeat units: MOT, LPS, LPSM

`MOT` lists the repeat units of each allele, detected from the allele's own sequence rather than taken from the catalog, so it shows what this sample carries: at RFC1, for example, the benign `AAAAG` or the pathogenic `AAGGG`.

- For each period from 1 to 100, STRdust finds the best-scoring stretch where the allele matches itself shifted by that period. This lets it see the repeat through flanking sequence in a padded catalog interval. Smaller periods are preferred over their multiples.
- Up to three units are reported, strongest first, joined by `/`: units of the same period that each cover at least a tenth of the stretch (a motif switch such as `AAGGG/AAAAG`, or interruptions such as `CAG/CAA`), and repeats of another period elsewhere in the allele (`CCTT/CT`).
- Copies of a long unit that differ in a few bases, as in a VNTR, count as one unit.
- Each unit is written in the rotation the reference repeat reads in, so all alleles and samples at a locus use the same rotation. That rotation is set by where the catalog interval starts, and may be `AGC` rather than `CAG` at HTT.
- Codon repeats with a degenerate base, such as polyalanine's `GCN`, list their common codons (`GCC/GCT`).
- `MOT` is `.` when no tandem repeat is found.

`LPS` is the *longest pure segment* of each allele, the measure that Danzi et al. (bioRxiv 2025.01.06.631535) found to be the strongest population-level predictor of pathogenic repeat loci. It is the length in bases of the longest run of consecutive whole copies of one unit with no interruption, flanks excluded. `LPSM` is that unit, written like `MOT`. A single copy counts as a run, so for a VNTR whose copies all differ slightly, `LPS` is one or two copies long. The units come from the same detection as `MOT`, but the segment itself is strict: a CAA in a CAG repeat, or an AGG in a CGG repeat, ends it, since interruptions are what `LPS` is meant to expose. Both are `.` when `MOT` is.

Because of ONT's homopolymer length errors, treat the `LPS` of a 1 bp unit from ONT data as approximate ([measurements](benchmarks.md#repeat-units)).

## How a record represents the repeat

A STRdust record describes one catalog interval, not a minimal variant:

- `POS`, `END` and `REF` always come from the target interval, never from the reads. The same BED entry therefore yields the same coordinates and the same `REF` in every sample, which is what makes records joinable across a cohort.
- `REF` and `ALT` carry the **whole repeat sequence**, not a parsimonious left-aligned allele. This is the usual convention among tandem repeat callers, but it means `bcftools norm` will realign most records and move their positions, breaking any join back to the catalog. Compare STRdust output with a truth set on the *unnormalised* records, or normalise both sides.
- `ALT` may describe bases lying just **outside** `[POS, END]`. Both modes deliberately count indels that the aligner placed near, but not inside, the annotated interval, because repeat boundaries in a catalog rarely agree with where an aligner puts an indel ([why](methods.md#reading-the-repeat-from-a-read---mode)). The allele *length* is right, but the record is not a strict "replace `REF` at these coordinates with `ALT`" statement, so reconstructing a haplotype from it (`bcftools consensus`) can place those bases up to a few tens of bases off. Read the lengths from `RB`, `FRB` and `MRL` rather than reconstructing them from `ALT`.
