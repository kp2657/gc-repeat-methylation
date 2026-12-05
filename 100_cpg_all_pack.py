#!/usr/bin/env python3
"""100: pack per-person CpG tsv.gz (hap, chrom, start, end, mod, typ, cov, nmod, nun, disc) from the FUSE-mounted outputs/cpg_all/raw into local compact arrays.
Out: ~/cpg_packed/<person>.npy (structured: chrom i1, pos i4, hap i1, cov i2, nmod i2; unique rows sorted by chrom,pos,hap) and <person>.off.npy (25 offsets by chrom code 1..24).
Usage: python 100_cpg_all_pack.py WORKERS [LIMIT]  (resumable)"""
import os, sys, glob, numpy as np, pandas as pd, concurrent.futures as cf
P = os.path.dirname(os.path.abspath(__file__)) + '/'; RAW = P + 'outputs/cpg_all/raw/'; OUT = os.path.expanduser('~') + '/cpg_packed/'; os.makedirs(OUT, exist_ok=True)
NW = int(sys.argv[1]); LIM = int(sys.argv[2]) if len(sys.argv) > 2 else None
CH = {'chr%d' % i: i for i in range(1, 23)}; CH['chrX'] = 23; CH['chrY'] = 24
DT = np.dtype([('chrom', 'i1'), ('pos', 'i4'), ('hap', 'i1'), ('cov', 'i2'), ('nmod', 'i2')])
def pack(f):
    p = os.path.basename(f).split('.')[0]; o = OUT + p + '.npy'
    if os.path.exists(o): return p, -1
    d = pd.read_csv(f, sep='\t', header=None, usecols=[0, 1, 2, 6, 7], names=['hap', 'chrom', 'start', 'cov', 'nmod'], dtype={'hap': 'i1', 'chrom': str, 'start': 'i4', 'cov': 'i4', 'nmod': 'i4'}, engine='c')
    d['c'] = d.chrom.map(CH); d = d.dropna(subset=['c']).drop_duplicates(['c', 'start', 'hap']).sort_values(['c', 'start', 'hap'])
    a = np.empty(len(d), DT); a['chrom'] = d.c.values; a['pos'] = d.start.values; a['hap'] = d.hap.values; a['cov'] = np.minimum(d['cov'].values, 32000); a['nmod'] = np.minimum(d.nmod.values, 32000)
    off = np.searchsorted(a['chrom'], np.arange(1, 26)); np.save(OUT + p + '.off.npy', off.astype(np.int64)); np.save(o + '.tmp.npy', a); os.rename(o + '.tmp.npy', o)
    return p, len(a)
if __name__ == '__main__':
    fs = sorted(glob.glob(RAW + '*.tsv.gz'))[:LIM]
    with cf.ProcessPoolExecutor(NW) as ex:
        for i, (p, n) in enumerate(ex.map(pack, fs, chunksize=4)):
            if i % 500 == 0: print(i, p, n, flush=True)
    print('done', len(fs), flush=True)
