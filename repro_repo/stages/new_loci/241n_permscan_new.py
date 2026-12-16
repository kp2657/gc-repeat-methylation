#!/usr/bin/env python3
"""241n: Fig 2 permutation scan (same statistic as pipeline/241c_permscan_full.py) for the 1,651 NEW loci.
Shim only: supplies the objects 241c gets from 153b/153a/128a (m, b, matrix, bed, K) from the new-loci data, then execs the unchanged 241c body.
 m.pers/pg/mm/ST/EN  <- ~/hap_rows_new (126n output + index), ancestry from ~/ancestry_preds.tsv
 b.build_XY           <- copy of 153a build_XY; lengths from new arrays (repeat units x motif length = bp approx), haplotag order from cohort_new l1,l2
 matrix(j)            <- extracted verbatim from 153b (MCOV substitution as in 241c)
Env as documented for Fig 2: MINC=3 T0=1.64 RMAX=200 RSTOP=10 (others default). LOCI=comma list of NEW bed indices. Output -> pilot/new_methyl/permscan/permscan_<OUTN>_s<SHARD>_INTERNAL.csv"""
import os,sys,re,types,collections,warnings,importlib.util,numpy as np,pandas as pd
warnings.filterwarnings('ignore')
H=os.path.expanduser('~')+'/'; W0=H+'workspace/workspace-outputs/20261117_AFF3_lrwgs_census/'; HERE=W0+'pipeline/'; NM=W0+'pilot/new_methyl/'
sys.path.insert(0,HERE)
CA=NM+'permscan/'; os.makedirs(CA,exist_ok=True)
hr=H+'hap_rows_new/'
pers_i=[int(l) for l in open(hr+'persons_new.txt') if l.strip()]
anc=pd.read_csv(H+'ancestry_preds.tsv',sep=chr(9)); amap=dict(zip(anc.research_id.astype(str),anc.ancestry_pred)); GR=['afr','amr','eas','eur','sas']
pg=np.array([GR.index(amap[str(p)]) if amap.get(str(p)) in GR else -1 for p in pers_i])
ix=np.load(hr+'hap_rows_new_index.npz'); mm=[np.load(hr+str(f),mmap_mode='r') for f in ix['files']]
m=types.SimpleNamespace(pers=np.array(pers_i),pg=pg,mm=mm,ST=ix['starts'],EN=ix['ends'])
man=[l.split(chr(9))[0] for l in open(W0+'pilot/results/full_v2/persons_scanned_manifest.tsv').read().split(chr(10))[1:] if l.strip()]
si={p:i for i,p in enumerate(man)}; sel=np.array([si[str(p)] for p in pers_i])
L1=np.load(H+'cohort_new/arrays/l1.npy',mmap_mode='r'); L2=np.load(H+'cohort_new/arrays/l2.npy',mmap_mode='r')
Lg=np.load(NM+'arrays/long_len_units_loci_major.npy',mmap_mode='r'); Sh=np.load(NM+'arrays/short_len_units_loci_major.npy',mmap_mode='r')
bed=[l.rstrip().split(chr(9)) for l in open(NM+'new1651.trgt.bed')]
mlen=np.array([len(x[3].split('MOTIFS=')[1].split(';')[0].split(',')[0]) for x in bed])
def build_XY(j):
    lo=np.asarray(Lg[j],float)[sel]*mlen[j]; sh=np.asarray(Sh[j],float)[sel]*mlen[j]; r1=np.asarray(L1[:,j],float)[sel]; r2=np.asarray(L2[:,j],float)[sel]
    base=np.isfinite(lo)&np.isfinite(sh)&np.isfinite(r1)&np.isfinite(r2)&(lo>0)&(m.pg>=0); gap=(lo-sh)>3*mlen[j]
    ok=base&(~gap|(r1!=r2)); ixs=np.where(ok)[0]; n=len(ixs)
    X=np.where(gap[ixs][:,None],np.where((r1[ixs]>r2[ixs])[:,None],np.stack([lo[ixs],sh[ixs]],1),np.stack([sh[ixs],lo[ixs]],1)),np.stack([lo[ixs],lo[ixs]],1))
    return ixs,X,np.zeros((n,2),bool)
b=types.SimpleNamespace(build_XY=build_XY,g=None,m=m)
K=pd.DataFrame({'idx':[],'person':[],'hap':[]})
src=open(HERE+'153b_fig3v12_B.py').read(); cut=src.split('from matplotlib.colors import LinearSegmentedColormap')[0].replace('cov>=5','cov>=%s'%os.environ.get('MCOV','5'))
exec('import numpy as np, pandas as pd'+chr(10)+cut[cut.find('def matrix'):],globals())
body=open(HERE+'241c_permscan_full.py').read().split('exec(cut,globals())')[1]
exec(body,globals())
