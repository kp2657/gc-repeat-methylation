#!/usr/bin/env python3
"""00i_make_universe_inputs.py -- present the merged 124,672-locus genotype table to the Fig 1 stages in the layout they already read.

Usage: python 00i_make_universe_inputs.py MERGED_DIR FUNNEL_DIR OLD_DIR OUT_DIR
  MERGED_DIR  00g output: a1.npy a2.npy locus_table.tsv (universe_index order)
  FUNNEL_DIR  00_locus_funnel.py output: locus_flags.tsv (motif_gc, map)
  OLD_DIR     trgt_full_parsed (persons.txt)
  OUT_DIR     writes arrays dir: a1.npy a2.npy (symlinks), persons.txt, loci.tsv (chrom,start,row; no header)
              and gc_rich_mappable_loci.bed (11 columns, same layout as the old genotyped-locus table)
Allele arrays are TRGT AL in bp (-1 missing); the Fig 1 rules convert to repeat motif units (bp / motif length).
BED columns: 1 chrom, 2 start_0based, 3 end_1based, 4 chrom:start-end, 5 ReferenceMotif, 6 class (gc_cpg if motif has CG else gc_nocpg),
7 motif_gc, 8 NA, 9 mappability, 10 end-start (bp), 11 NA. Stage 00a reads columns 1-5 only; columns 8 and 11 are not used downstream.
"""
import sys, os, csv, shutil

def main():
    md, fd, od, out = sys.argv[1:5]
    os.makedirs(out, exist_ok=True)
    for n in ('a1.npy', 'a2.npy'):
        dst = os.path.join(out, n)
        if os.path.lexists(dst): os.remove(dst)
        os.symlink(os.path.abspath(os.path.join(md, n)), dst)
    shutil.copy(os.path.join(od, 'persons.txt'), os.path.join(out, 'persons.txt'))
    flags = {}
    with open(os.path.join(fd, 'locus_flags.tsv')) as f:
        for d in csv.DictReader(f, delimiter=chr(9)):
            if d['genotypable'] == 'True':
                flags[(d['chrom'], d['start_0based'])] = d
    n = 0
    with open(os.path.join(md, 'locus_table.tsv')) as f, open(os.path.join(out, 'loci.tsv'), 'w') as lo, open(os.path.join(out, 'gc_rich_mappable_loci.bed'), 'w') as bo:
        for d in csv.DictReader(f, delimiter=chr(9)):
            c, s, e, m = d['chrom'], d['start_0based'], d['end_1based'], d['ReferenceMotif']
            fl = flags[(c, s)]
            lo.write(chr(9).join([c, s, d['universe_index']]) + chr(10))
            cls = 'gc_cpg' if 'CG' in m else 'gc_nocpg'
            bo.write(chr(9).join([c, s, e, '%s:%s-%s' % (c, s, e), m, cls, fl['motif_gc'], 'NA', fl['map'], str(int(e) - int(s)), 'NA']) + chr(10))
            n += 1
    print('loci', n, 'written to', out)

if __name__ == '__main__':
    main()
