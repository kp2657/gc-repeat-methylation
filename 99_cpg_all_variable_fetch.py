#!/usr/bin/env python3
"""90: pilot CpG-resolution methylation for the 123 loci from the AoU v9 per-haplotype pb-CpG-tools beds.
Usage: python 90_cpg_pilot_fetch.py N WORKERS   (N persons; resumable; person-level output stays on the Workbench)"""
import os, sys, subprocess, time, gzip, numpy as np, pandas as pd, concurrent.futures as cf
P = os.path.dirname(os.path.abspath(__file__)) + '/'
O = P + 'outputs/cpg_all/'; os.makedirs(O + 'raw', exist_ok=True)
PJ = os.environ['GOOGLE_CLOUD_PROJECT']; W = 1000
BASE = 'gs://vwb-aou-datasets-controlled/v9/wgs/long_read/methylation/'
N = int(sys.argv[1]); NW = int(sys.argv[2])
loci = pd.read_csv(O + 'loci_nonhit.csv')
if not os.path.exists(O + 'persons.csv'):
    cov = pd.read_csv(P + 'outputs/fig1/person_covariates.csv')
    have = set(int(l.rstrip('/').split('/')[-1]) for l in subprocess.run(['gsutil', '-u', PJ, 'ls', BASE], capture_output=True, text=True).stdout.split() if l.rstrip('/').split('/')[-1].isdigit())
    L = np.load(P + 'inputs/trgt_parsed/long_len_loci_major.npy', mmap_mode='r')
    X = np.asarray(L[loci.idx.values, :], dtype='float32'); X[X <= 0] = np.nan
    print('array', L.shape, 'nan frac', float(np.isnan(X).mean()))
    p98 = np.nanpercentile(X, 98, axis=1)
    ext = np.nansum(X > p98[:, None], axis=0)
    cov['n_ext'] = ext; cov = cov[cov.person.isin(have)].reset_index(drop=True)
    rng = np.random.default_rng(1)
    cov['r'] = rng.random(len(cov))
    top = cov.sort_values(['n_ext', 'r'], ascending=[False, True]).head(34)
    rest = cov.drop(top.index)
    mid = rest[rest.n_ext.between(1, 3)].sort_values('r').head(33)
    low = rest.drop(mid.index)[lambda d: d.n_ext == 0].sort_values('r').head(33)
    pd.concat([top.assign(grp='many_extreme'), mid.assign(grp='few_extreme'), low.assign(grp='none')]).drop(columns='r')[['person', 'grp', 'n_ext', 'ancestry_pred', 'age', 'male']].to_csv(O + 'persons.csv', index=False)
pers = pd.read_csv(O + 'persons.csv').person.tolist()[:N]
regs = ['%s:%d-%d' % (r.chrom, max(1, r.s - W), r.e + W) for r in loci.itertuples()]
_tok = {'t': '', 'ts': 0}
import threading
_lock = threading.Lock()
def env(force=False):
    with _lock:
        if force or time.time() - _tok['ts'] > 900 or not _tok['t']:
            for _ in range(4):
                t = subprocess.run('gcloud auth print-access-token', shell=True, capture_output=True, text=True).stdout.strip()
                if t: _tok['t'] = t; _tok['ts'] = time.time(); break
                time.sleep(3)
        return dict(os.environ, GCS_OAUTH_TOKEN=_tok['t'], GCS_REQUESTER_PAYS_PROJECT=PJ)
def fetch(p):
    out = O + 'raw/%d.tsv.gz' % p
    if os.path.exists(out): return p, 0, 0, 'skip'
    t0 = time.time(); n = 0; lines = []
    for hap in (1, 2):
        u = '%s%d/%d.hap%d.bed.gz' % (BASE, p, p, hap)
        for att in range(4):
            r = subprocess.run(['tabix', u] + regs, capture_output=True, text=True, env=env(force=att > 0), timeout=900)
            if not (r.returncode != 0 and not r.stdout): break
            time.sleep(5 * (att + 1))
        if r.returncode != 0 and not r.stdout: return p, 0, time.time() - t0, 'ERR ' + r.stderr[:200].replace(chr(10), ' ')
        for l in r.stdout.split('\n'):
            if l: lines.append('%d\t%s\n' % (hap, l)); n += 1
    with gzip.open(out + '.tmp', 'wt') as f: f.writelines(lines)
    os.rename(out + '.tmp', out)
    return p, n, time.time() - t0, 'ok'
t0 = time.time()
with cf.ThreadPoolExecutor(NW) as ex, open(O + 'fetch_log.tsv', 'a') as lg:
    for p, n, s, st in ex.map(fetch, pers):
        lg.write('%d\t%d\t%.1f\t%s\n' % (p, n, s, st)); lg.flush()
print('done', len(pers), 'persons', round(time.time() - t0, 1), 's')
