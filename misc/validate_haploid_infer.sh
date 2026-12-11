#!/usr/bin/env bash
# Check `--haploid infer` against known sex on many samples.
#
# usage: validate_haploid_infer.sh STRdust reference.fa samples.tsv [first line] > infer.tsv
#   samples.tsv: <cram/bam path> <TAB> <known sex, e.g. M/F> (no header)
#   first line: resume from this line of samples.tsv (the header is then not printed)
# Prints: sample, known sex, inferred haploid list, the depth summary line, seconds.
# A sample that cannot be inferred (missing file, too little depth) gets a MISSING or ERROR row
# and the loop carries on.
# Single-threaded and niced: each sample only reads ~100 small windows.
set -uo pipefail
STRDUST=${1:?STRdust binary}
REF=${2:?reference fasta}
SAMPLES=${3:?samples.tsv}
FIRST=${4:-1}
# a single tiny locus: the run is only there for the inference log lines
REGION=${REGION:-chrX:50000000-50000010} # set REGION=X:50000000-50000010 for unprefixed names

[[ "$FIRST" == 1 ]] && printf "sample\tknown\tinferred_haploid\tdepths\tseconds\n"
tail -n +"$FIRST" "$SAMPLES" | while IFS=$'\t' read -r aln sex; do
    [[ -z "$aln" ]] && continue
    if [[ ! -e "$aln" ]]; then
        printf "%s\t%s\tMISSING\t\t0\n" "$(basename "$aln")" "$sex"
        continue
    fi
    start=$(date +%s.%N)
    log=$(RUST_LOG=info nice -n 10 "$STRDUST" --haploid infer -t 1 -r "$REGION" "$REF" "$aln" 2>&1 >/dev/null)
    secs=$(echo "$(date +%s.%N) - $start" | bc)
    depths=$(grep -m1 -o 'autosomal depth .*' <<<"$log" | tr '\t' ' ')
    inferred=$(grep -m1 -o 'treating .* as haploid' <<<"$log" | sed 's/treating \(.*\) as haploid/\1/')
    [[ -z "$inferred" ]] && inferred="ERROR: $(grep -m1 ERROR <<<"$log" | cut -c1-200)"
    printf "%s\t%s\t%s\t%s\t%.1f\n" "$(basename "$aln")" "$sex" "$inferred" "$depths" "$secs"
done
