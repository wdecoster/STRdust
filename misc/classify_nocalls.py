#!/usr/bin/env python3
"""Why did STRdust leave loci uncalled? Sort every locus without a full genotype by cause.

usage: classify_nocalls.py strdust.vcf[.gz] [--catalog targets.bed] [--support 3]

A locus counts as called (as in TR-Benchmarking's evaluate) only when every allele has an
FRB length, so half-calls (0|.) are uncalled too. A no-call keeps the read counts its path
had in SUP, which tells the paths apart:

  no_record        catalog locus without a VCF record (needs --catalog): a processing error
  no_reference     REF is N: the locus could not be read from the reference
  no_reads         SUP 0: no read overlapped the locus
  phased_short     SUP n1,n2 with n1 + n2 >= support: both haplotypes had enough tagged
                   reads, but one had too few spanning ones (and too few clips for a half-call)
  phased_low       SUP n1,n2 with n1 + n2 < support: too few reads, even after pooling
  pooled_low       SUP n: unphased, haploid or fallback reads fewer than --support
  half_call        one allele called, the other unresolved (0|.)
  other            anything else without a full genotype

Standard library only.
"""
import argparse
import gzip
from collections import Counter


def opener(path):
    return gzip.open(path, 'rt') if path.endswith('.gz') else open(path)


def classify(ref, info, fmt, sample, support):
    f = dict(zip(fmt.split(':'), sample.split(':')))
    frb = f.get('FRB', '.').split(',')
    if frb and all(x not in ('.', '') for x in frb):
        return None
    if ref == 'N':
        return 'no_reference'
    gt = f.get('GT', '.')
    alleles = gt.replace('|', '/').split('/')
    if any(a not in ('.', '') for a in alleles) and any(a in ('.', '') for a in alleles):
        return 'half_call'
    sup = [x for x in f.get('SUP', '.').split(',') if x not in ('.', '')]
    if sup == ['0']:
        return 'no_reads'
    if len(sup) == 2:
        return 'phased_short' if sum(map(int, sup)) >= support else 'phased_low'
    if len(sup) == 1:
        return 'pooled_low'
    return 'other'


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('vcf')
    ap.add_argument('--catalog', help='BED of the loci that were genotyped, to count missing records')
    ap.add_argument('--support', type=int, default=3)
    args = ap.parse_args()

    counts = Counter()
    short_sup = Counter()      # SUP of phased_short loci, as (more, fewer)
    flags = Counter()          # INFO flags of uncalled loci
    seen = set()
    n = 0
    with opener(args.vcf) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            c = line.rstrip('\n').split('\t')
            n += 1
            seen.add((c[0], c[1]))
            cls = classify(c[3], c[7], c[8], c[9], args.support)
            if cls is None:
                counts['called'] += 1
                continue
            counts[cls] += 1
            for fl in c[7].split(';'):
                if '=' not in fl and fl:
                    flags[(cls, fl)] += 1
                elif fl.startswith('UNSPANNED_EXPANSION='):
                    flags[(cls, 'UNSPANNED_EXPANSION')] += 1
            if cls == 'phased_short':
                sup = sorted(map(int, c[9].split(':')[c[8].split(':').index('SUP')].split(',')[:2]))
                short_sup[(sup[1], sup[0])] += 1
    if args.catalog:
        # VCF POS is the 1-based start STRdust writes, the BED start + 1
        with opener(args.catalog) as fh:
            for line in fh:
                if not line.strip() or line.startswith(('#', 'track')):
                    continue
                c = line.split('\t')
                if (c[0], str(int(c[1]) + 1)) not in seen:
                    counts['no_record'] += 1
                    n += 1

    print(f'loci\t{n}')
    for cls, k in counts.most_common():
        print(f'{cls}\t{k}\t{100 * k / n:.2f}%')
    if flags:
        print('\nflags on uncalled loci')
        for (cls, fl), k in sorted(flags.items(), key=lambda x: -x[1]):
            print(f'{cls}\t{fl}\t{k}')
    if short_sup:
        print('\nphased_short: spanning reads on the better, worse haplotype (most common)')
        for (hi, lo), k in short_sup.most_common(10):
            print(f'{hi},{lo}\t{k}')


if __name__ == '__main__':
    main()
