# Tuning and hardcoded parameters

Maximising sensitivity for pathogenic expansions is a priority, and several heuristics behind it are **hardcoded constants** rather than command-line options. An option is only worth having if users can tell how to tune it, and exposing all of these would lengthen the option list without helping most users. Each is a documented constant in the source, so it can be changed, and promoted to an option if cohort experience shows a need:

| Parameter | Value | Source | Tuning |
|---|---|---|---|
| `EXPANSION_OUTLIER` min reads / ratio | ≥ 2 reads, > 2x longer allele | `src/genotype.rs` | Lower either for more sensitivity to few-read expansions, at the cost of more artifact flags |
| `IMPRECISE_LENGTH` length CV | > 0.2 | `src/consensus.rs` | Lower flags more loci as length-imprecise; raise to flag only the most spread-out |
| `UNSPANNED_EXPANSION` minimum clip | ≥ 100 bp, within 100 bp of the repeat | `src/parse_bam.rs` | Lower to catch expansions only slightly longer than the reads, at the cost of flagging aligner clipping noise |
| `UNSPANNED_EXPANSION` margin | clip > called allele + 200 bp | `src/genotype.rs` | For raising the flag next to a called allele, and with `--unphased` for leaving a second allele unresolved. Lower to do both more readily, at the cost of flagging complete calls and turning correct homozygous expansion calls into half-calls |
| `DISCORDANT_LENGTH` ratio (`--unphased both`) | > 2x longer allele | `src/genotype.rs` | Lower to surface smaller Ward/DBSCAN disagreements for review |
| DBSCAN radius (`eps`) | 0.4 | `src/phase_insertions.rs` | Smaller: tighter and more clusters, more reads dropped to noise, which can undercall length-variable expansions. Larger: looser clusters that can merge distinct alleles. Adjust in ±0.1 steps and watch `NCLUSTERS` |
| DBSCAN length weight | 0.3 | `src/phase_insertions.rs` | Lower: composition dominates, keeping length-variable expansions together. Higher: length matters more, separating same-motif alleles that differ only in length, more like `ward` |
| `FLANK_MIN_INDEL` (`--mode fast`) | 3 bases | `src/parse_bam.rs` | Smallest insertion in the flank that counts towards the allele. Lower, and single-base alignment noise beside the locus moves allele lengths; higher, and small repeat-boundary indels are missed. Weakly determined: anything from 3 to 10 performed within noise on the sample tested |
| `CLIP_SEARCH` (`--mode fast`) | 100 bases | `src/parse_bam.rs` | How close a clipped alignment end must be for the read to be dropped. Raising it drops more reads and sends more loci to `sensitive`, the safe direction; lowering it risks a reference-length allele for a read that clipped through an expansion |

If you have a challenging repeat expansion where the defaults do not work well, we would be happy to work with you: please [open an issue](https://github.com/wdecoster/STRdust/issues) with details.
