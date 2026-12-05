#!/usr/bin/env python3
# 126b: window-free methylation-first outlier calls per locus, cross-fit by person halves.
# Per half X (discovery): among sliding windows of W in (5,8,12) consecutive flank CpGs covered (cov>=3) by the haplotype, pick the window with most outlier haplotypes
# (robust z within ancestry >=5 and |shift|>=0.20 vs ancestry median). Test in half Y: count outliers in that window (Y-only median/MAD). Both directions pooled.
# usage: python 126b_hap_outliers.py J0 J1 TAG   (locus list positions J0..J1)
import os,sys,glob,time,importlib.util,numpy as np,pandas as pd
J0=0; J1=0; TAG='x'
D=os.path.dirname(os.path.abspath(__file__))+'/'; R=D+'outputs/cpg_all/hap_rows2/'
CAP=float(os.environ.get('CAP','1.0')); ZT=5.0; DT=0.20; SIG=0.03; WS=(5,8,12); MING=50; MINHAP=100
sys.argv=['x','10','1']
spec=importlib.util.spec_from_file_location('m103',D+'103_cpg_person_level_window_free.py'); m=importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
_g=m.setup(); pers=np.array(_g['pers']); NPER=len(pers); RM=np.asarray(_g['rowmap'])
anc=pd.read_csv(glob.glob(os.path.expanduser('~/workspace/vwb-aou-datasets-controlled-v9/')+'v9/wgs/short_read/snpindel/aux/ancestry/ancestry_preds.tsv')[0],sep=chr(9))
amap=dict(zip(anc.research_id.astype(str),anc.ancestry_pred)); GR=['afr','amr','eas','eur','sas']
pg=np.array([GR.index(amap[str(p)]) if amap.get(str(p)) in GR else -1 for p in pers]); ph=(np.arange(NPER)%2)
ix=np.load(D+'outputs/cpg_all/hap_rows2_index.npz'); files=ix['files']; ST=ix['starts']; EN=ix['ends']
mm=[np.load(R+f,mmap_mode='r') for f in files]
loci=[]
def robust(v):
    c=np.median(v); return c,max(1.4826*np.median(np.abs(v-c)),SIG)
def stats(mean,cov,hg,sel,w):
    # mean/cov arrays over haps for window; returns outlier mask, delta, z for haps in sel with cov
    z=np.full(len(mean),np.nan); dl=z.copy()
    for gi in range(5):
        mk=sel&cov&(hg==gi)
        if mk.sum()<MING: continue
        c,sg=robust(mean[mk]); dl[mk]=mean[mk]-c; z[mk]=dl[mk]/sg
        if (np.abs(z[mk])>=ZT).__and__(np.abs(dl[mk])>=DT).mean()>CAP: z[mk]=np.nan; dl[mk]=np.nan  # common alternative state, not an outlier
    return dl,z

import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H0=os.path.expanduser('~')+'/'
L1=np.load(H0+'cohort_v2/arrays_hp_len/l1.npy',mmap_mode='r'); L2=np.load(H0+'cohort_v2/arrays_hp_len/l2.npy',mmap_mode='r')
JL=[276,134,181,290,71,283,17,36,45,174,119,279]
fig,axs=plt.subplots(3,4,figsize=(13,8.5))
for ax,j in zip(axs.ravel(),JL):
    parts=[mm[f][ST[f,j]:EN[f,j]] for f in range(len(mm)) if EN[f,j]>ST[f,j]]
    a=np.concatenate(parts); a=a[(a['h']==1)|(a['h']==2)]
    hid=a['p'].astype(np.int64)*2+(a['h']-1); uh,hi=np.unique(hid,return_inverse=True); up,ci=np.unique(a['pos'],return_inverse=True); nc=len(up)
    cov=np.zeros((len(uh),nc),np.float32); nm=np.zeros_like(cov); cov[hi,ci]=a['cov']; nm[hi,ci]=a['nm']
    P=(uh//2).astype(int); hg=pg[P]; hf=ph[P]; hp=(uh%2)+1
    pres=(cov>0).astype(np.int32); cc=np.cumsum(np.pad(pres,((0,0),(1,0))),1); cs=np.cumsum(np.pad(cov,((0,0),(1,0))),1); ns=np.cumsum(np.pad(nm,((0,0),(1,0))),1)
    xs=[];ys=[];os_=[];info=[]
    for X,Y in ((0,1),(1,0)):
        best=None
        for W in WS:
            if nc<W: continue
            allc=(cc[:,W:]-cc[:,:-W])==W; sc=cs[:,W:]-cs[:,:-W]; sn=ns[:,W:]-ns[:,:-W]; mean=np.where(allc,sn/np.maximum(sc,1),np.nan)
            for s0 in range(nc-W+1):
                cv=allc[:,s0]
                if (cv&(hf==X)).sum()<MINHAP: continue
                dl,z=stats(mean[:,s0],cv,hg,hf==X,W); k=int(((np.abs(z)>=ZT)&(np.abs(dl)>=DT)).sum())
                if best is None or k>best[0]: best=(k,W,s0)
        if best is None: continue
        k0,W,s0=best; allc=(cc[:,W:]-cc[:,:-W])==W; sc=cs[:,W:]-cs[:,:-W]; sn=ns[:,W:]-ns[:,:-W]; mean=np.where(allc,sn/np.maximum(sc,1),np.nan)
        cv=allc[:,s0]; dl,z=stats(mean[:,s0],cv,hg,hf==Y,W); o=(np.abs(z)>=ZT)&(np.abs(dl)>=DT); fin=np.isfinite(z)
        ln=np.where(hp==1,L1[RM[P],j],L2[RM[P],j]).astype(float)
        xs.append(ln[fin]); ys.append(mean[fin,s0]); os_.append(o[fin]); info.append('%d CpG @%d..%d'%(W,up[s0],up[s0+W-1]))
    if not xs: ax.set_title('idx %d: no window'%j,fontsize=8); continue
    x=np.concatenate(xs); y=np.concatenate(ys); o=np.concatenate(os_); ok=np.isfinite(x)&(x>0)
    ax.scatter(x[ok&~o],y[ok&~o],s=2,alpha=0.15,c='0.35',lw=0); ax.scatter(x[ok&o],y[ok&o],s=7,c='#D55E00',lw=0)
    ax.set_xscale('log'); ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator()); ax.set_title('idx %d  %d outliers  %s'%(j,int((o&ok).sum()),info[0]),fontsize=7); ax.tick_params(labelsize=7)
for ax in axs[:,0]: ax.set_ylabel('window-free region methylation',fontsize=8)
for ax in axs[-1]: ax.set_xlabel('haplotype repeat length',fontsize=8)
plt.tight_layout(); plt.savefig(D+'outputs/figs/fig_len_x_meth_windowfree_examples.png',dpi=130); print('saved127b',flush=True)
