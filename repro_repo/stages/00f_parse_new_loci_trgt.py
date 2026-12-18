#!/usr/bin/env python3
"""00f_parse_new_loci_trgt.py -- TRGT VCFs (new loci) -> allele-length arrays in bp.

Usage: python 00f_parse_new_loci_trgt.py VCF_DIR LOCI_INDEX PERSONS_TXT OUT_DIR [NPROC]
  VCF_DIR      directory of <person_id>.vcf.gz written by trgt_batch.py (setup_and_run_trgt_new.sh)
  LOCI_INDEX   new_loci_index.tsv (columns chrom start end ID motif LocusId); rows with ID N<k> are new loci,
               rows with ID C<k> are control loci (already genotyped; used for concordance only, not output)
  PERSONS_TXT  person order of the existing genotype arrays (trgt_full_parsed/persons.txt), one id per line
  OUT_DIR      output: a1_new.npy, a2_new.npy (int32, loci x persons, allele length in bp, -1 = missing),
               new_loci.tsv (row order of the arrays), parse_qc.txt
Allele lengths are TRGT's AL field (bp), the same unit as the existing a1.npy / a2.npy.
Person-level outputs stay in the workspace bucket and never go into git.
"""
import sys, os, gzip, numpy as np
from multiprocessing import Pool

def load_index(path):
    rows = [l.rstrip(chr(10)).split(chr(9)) for l in open(path)]
    hdr, rows = rows[0], rows[1:]
    ci = hdr.index('ID')
    new = [r for r in rows if r[ci].startswith('N')]
    new.sort(key=lambda r: int(r[ci][1:]))
    return hdr, new, ci

def parse_one(args):
    vcf, id2row, nloci = args
    a1 = np.full(nloci, -1, dtype=np.int32)
    a2 = np.full(nloci, -1, dtype=np.int32)
    if not os.path.exists(vcf):
        return None
    for l in gzip.open(vcf, 'rt'):
        if l[0] == '#':
            continue
        x = l.split(chr(9))
        info = x[7]
        p = info.find('TRID=')
        if p < 0:
            continue
        tr = info[p + 5:].split(';')[0]
        i = id2row.get(tr)
        if i is None:
            continue
        d = dict(zip(x[8].split(':'), x[9].rstrip().split(':')))
        al = d.get('AL', '.').split(',')
        try:
            v = [int(a) for a in al]
        except ValueError:
            v = []
        if len(v) == 1:
            v = v * 2
        if len(v) >= 2:
            a1[i], a2[i] = v[0], v[1]
    return a1, a2

if __name__ == '__main__':
    vcf_dir, idx, persons, out = sys.argv[1:5]
    nproc = int(sys.argv[5]) if len(sys.argv) > 5 else 12
    os.makedirs(out, exist_ok=True)
    hdr, new, ci = load_index(idx)
    nloci = len(new)
    id2row = {r[ci]: i for i, r in enumerate(new)}
    plist = [l.strip() for l in open(persons) if l.strip()]
    npers = len(plist)
    with open(os.path.join(out, 'new_loci.tsv'), 'w') as f:
        f.write(chr(9).join(hdr) + chr(10))
        for r in new:
            f.write(chr(9).join(r) + chr(10))
    tmp = os.environ.get('TMPDIR', '/tmp')
    P1 = np.lib.format.open_memmap(os.path.join(tmp, 'a1_pxl.npy'), mode='w+', dtype=np.int32, shape=(npers, nloci))
    P2 = np.lib.format.open_memmap(os.path.join(tmp, 'a2_pxl.npy'), mode='w+', dtype=np.int32, shape=(npers, nloci))
    nmiss_person = 0
    jobs = [(os.path.join(vcf_dir, p + '.vcf.gz'), id2row, nloci) for p in plist]
    with Pool(nproc) as pool:
        for j, res in enumerate(pool.imap(parse_one, jobs, chunksize=4)):
            if res is None:
                P1[j, :] = -1; P2[j, :] = -1; nmiss_person += 1
            else:
                P1[j, :], P2[j, :] = res
            if j % 1000 == 0:
                print('parsed', j, '/', npers, flush=True)
    P1.flush(); P2.flush()
    for name, P in (('a1_new.npy', P1), ('a2_new.npy', P2)):
        O = np.lib.format.open_memmap(os.path.join(out, name), mode='w+', dtype=np.int32, shape=(nloci, npers))
        for s in range(0, nloci, 2000):
            O[s:s + 2000, :] = np.asarray(P[:, s:s + 2000]).T
        O.flush()
    miss = (np.asarray(P1) < 0)
    per_locus = miss.mean(axis=0)
    with open(os.path.join(out, 'parse_qc.txt'), 'w') as f:
        f.write('loci %d persons %d persons_without_vcf %d' % (nloci, npers, nmiss_person) + chr(10))
        f.write('overall_missing_rate %.5f' % miss.mean() + chr(10))
        f.write('loci_missing_gt_5pct %d loci_missing_gt_20pct %d' % ((per_locus > .05).sum(), (per_locus > .2).sum()) + chr(10))
    print(open(os.path.join(out, 'parse_qc.txt')).read())
