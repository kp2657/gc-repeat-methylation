#!/usr/bin/env python3
"""00g_merge_genotype_universe.py -- merge old (89,841-locus) and new (35,787-locus) TRGT allele-length arrays
into one table over the funnel universe (genotypable loci, 124,672).

Usage: python 00g_merge_genotype_universe.py FUNNEL_DIR OLD_DIR NEW_DIR OUT_DIR
  FUNNEL_DIR  00_locus_funnel.py output (locus_flags.tsv with flags genotypable, already_genotyped, to_genotype)
  OLD_DIR     trgt_full_parsed: a1.npy a2.npy (89,841 x persons, bp, -1 missing), loci.tsv (chrom,start,row; no header), persons.txt
  NEW_DIR     00f output: a1_new.npy a2_new.npy (35,787 x persons), new_loci.tsv (index rows, LocusId column)
  OUT_DIR     a1.npy a2.npy (124,672 x persons, int32 bp, -1 missing) and locus_table.tsv
locus_table.tsv columns: universe_index, source (old/new), old_row (89,841 numbering, NA for new), new_row (NA for old),
  chrom, start_0based, end_1based, LocusId, ReferenceMotif, CanonicalMotif.
Person-level arrays stay in the bucket, never in git.
"""
import sys, os, csv, numpy as np

def main():
    fd, od, nd, out = sys.argv[1:5]
    os.makedirs(out, exist_ok=True)
    rows = []
    with open(os.path.join(fd, 'locus_flags.tsv')) as f:
        r = csv.DictReader(f, delimiter=chr(9))
        for d in r:
            if d['genotypable'] == 'True':
                rows.append(d)
    print('genotypable rows', len(rows), flush=True)
    old_key = {}
    dup = 0
    for l in open(os.path.join(od, 'loci.tsv')):
        c, s, i = l.rstrip(chr(10)).split(chr(9))[:3]
        k = (c, s)
        if k in old_key:
            dup += 1
        old_key[k] = int(i)
    print('old loci', len(old_key), 'duplicate (chrom,start) keys', dup, flush=True)
    new_hdr = None; new_row = {}
    with open(os.path.join(nd, 'new_loci.tsv')) as f:
        rd = csv.reader(f, delimiter=chr(9))
        new_hdr = next(rd); li = new_hdr.index('LocusId')
        for i, x in enumerate(rd):
            new_row[x[li]] = i
    A1o = np.load(os.path.join(od, 'a1.npy'), mmap_mode='r'); A2o = np.load(os.path.join(od, 'a2.npy'), mmap_mode='r')
    A1n = np.load(os.path.join(nd, 'a1_new.npy'), mmap_mode='r'); A2n = np.load(os.path.join(nd, 'a2_new.npy'), mmap_mode='r')
    npers = A1o.shape[1]
    assert A1n.shape[1] == npers, 'person count mismatch'
    n = len(rows)
    O1 = np.lib.format.open_memmap(os.path.join(out, 'a1.npy'), mode='w+', dtype=np.int32, shape=(n, npers))
    O2 = np.lib.format.open_memmap(os.path.join(out, 'a2.npy'), mode='w+', dtype=np.int32, shape=(n, npers))
    nold = nnew = nunres = 0
    with open(os.path.join(out, 'locus_table.tsv'), 'w') as lt:
        lt.write(chr(9).join(['universe_index', 'source', 'old_row', 'new_row', 'chrom', 'start_0based', 'end_1based', 'LocusId', 'ReferenceMotif', 'CanonicalMotif']) + chr(10))
        for u, d in enumerate(rows):
            src = None; o = nr = 'NA'
            if d['already_genotyped'] == 'True':
                i = old_key.get((d['chrom'], d['start_0based']))
                if i is not None:
                    O1[u, :] = A1o[i, :]; O2[u, :] = A2o[i, :]; src = 'old'; o = i; nold += 1
            if src is None and d['to_genotype'] == 'True':
                j = new_row.get(d['LocusId'])
                if j is not None:
                    O1[u, :] = A1n[j, :]; O2[u, :] = A2n[j, :]; src = 'new'; nr = j; nnew += 1
            if src is None:
                O1[u, :] = -1; O2[u, :] = -1; src = 'unresolved'; nunres += 1
            lt.write(chr(9).join([str(u), src, str(o), str(nr), d['chrom'], d['start_0based'], d['end_1based'], d['LocusId'], d['ReferenceMotif'], d['CanonicalMotif']]) + chr(10))
            if u % 20000 == 0:
                print('merged', u, '/', n, flush=True)
    O1.flush(); O2.flush()
    msg = 'universe %d old %d new %d unresolved %d persons %d' % (n, nold, nnew, nunres, npers)
    open(os.path.join(out, 'merge_qc.txt'), 'w').write(msg + chr(10))
    print(msg, flush=True)

if __name__ == '__main__':
    main()
