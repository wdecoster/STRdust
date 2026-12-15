# Accuracy, speed and memory

For how the current release compares with other genotypers, see the [living TR benchmark dashboard](https://wdecoster.github.io/gigabaseorgigabyte/trbench/), which follows each new release of the tested tools on nanopore data. In [a published benchmark of repeat genotypers](https://www.biorxiv.org/content/10.64898/2026.02.28.708646v1), STRdust v0.16.0 was the best of the tested tools at detecting pathogenic alleles.

The measurements below come from one sample and one chemistry unless stated otherwise. The ordering between settings should carry over to other data; the absolute numbers should not be quoted as universal.

## `--priority`

On HG002 (ONT R10, one flow cell, phased, 42,402 loci of the TR benchmark catalog), compared with allele sequences from the T2T Q100 assembly:

| `--priority` | exact length | exact sequence | exact sequence, VNTR |
|---|---|---|---|
| `sensitive` (default since v1.6.0) | 97.15% | 96.57% | 98.11% |
| `balanced` (default before v1.6.0) | 97.15% | 91.88% | 92.65% |

Lengths are the same under both, and under `precise`: these three settings only change `GT` and `ALT`. Of the 35,749 loci where both haplotypes equal the reference, 33 gained a false variant from consensus noise under `sensitive`, against about 2,000 loci where a real variant was no longer dropped.

`expanded` changes which loci are genotyped. On 50,000 loci, the fast reference check fires on 18,078 loci instead of 2,059, cutting CPU time by 15%, with slightly *better* overall concordance: a locus answered cheaply is one that full genotyping does not get to answer wrongly. The price is resolution below about 3 bases: exact concordance at loci whose true allele differs by 1-10 bp falls from 57.4% to 52.0%. Long expansions are unaffected. At the loci it answers, `RB` and `MRL` are `0` (every read matched the reference length) and `SUP` and `SC` are `.` (no consensus was built). Such loci are never left as no-calls, so `expanded` also reports lengths where the consensus path would have produced none. These figures describe genotype calls, not the detection of long expansions, which is far less sensitive to this setting.

## `--mode`

On a 30x ONT genome, `fast` genotyped 2,000 catalog loci in 7 s of CPU time, against 1,016 s for `sensitive` (140x faster, with a peak memory of 284 MB against 643 MB). Per-haplotype median read lengths (`MRL`) were identical to `sensitive` for 56% of alleles and within 2 bp for 93%.

Against the GIAB HG002 tandem repeat truth set, on 50,000 adotto loci, `fast` had the exact allele length more often than `sensitive` (85.0% against 81.4%), including at long expansions. This is a different and harder set of loci and truth than the 42,402 loci above, so the two percentages are not comparable.

## Repeat units

- **`MOT`:** no tandem repeat was found in about a quarter of the adotto catalog's intervals on chr2, which are padded and often impure. Where a unit was found, the first one (or a divisor of the annotated unit, where the annotation is a multiple) agreed with adotto's annotation for 74% of intervals.
- **`LPS`:** on one sample sequenced with both ONT and HiFi (5,000 random adotto loci, about 8,300 alleles of the same length), the two technologies gave an identical `LPS` for 96-98% of alleles with a unit of 2 bp or more (within 2 bp for 98%). For homopolymers, ONT's length errors make `LPS` identical for only 43% (within 1 bp for 82%).

## Memory use

With a CRAM, memory use is set mostly by the number of threads rather than by the size of the catalog. Each thread has its own CRAM reader, and htslib keeps the reference sequence of the chromosome being decoded in memory, together with the previously used one. A thread can therefore hold up to two whole chromosomes: up to about 0.5 GB with GRCh38, whose largest chromosomes are about 250 Mb. Count on roughly 0.5 GB per thread with a CRAM (8 GB for `-t 16`), plus the reads being genotyped, which grow with coverage. A BAM needs no reference to decode, and a thread then uses a few tens of MB.

On a 30x ONT CRAM, the 429,000 TRExplorer loci of chr1 peaked at 2.7 GB with `-t 4` and 7.4 GB with `-t 16`, and the 5.3 million loci of the whole catalog at 9.6 GB with `-t 16`. Memory did not grow with the number of loci (it stayed at about 2.2 GB from 150,000 to 410,000 loci with `-t 4`), and the reference cache accounted for about 70% of the peak.

## Allocator

STRdust uses jemalloc as its memory allocator. The static Linux binary would otherwise use musl's allocator, which lets only one thread allocate at a time: the chr1 run above took 610 s with `-t 16`, against 143 s with jemalloc, with identical output. On catalogs spread thinly over the genome the gain is smaller (with `-t 16`, 3:48 against 3:03 for the 50,000 GIAB tier-1 loci), since reading the CRAM then takes a larger share of the time. Building with `--no-default-features` falls back to the system allocator.
