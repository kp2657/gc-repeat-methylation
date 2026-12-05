#!/usr/bin/env python3
# 126b: window-free methylation-first outlier calls per locus, cross-fit by person halves.
# Per half X (discovery): among sliding windows of W in (5,8,12) consecutive flank CpGs covered (cov>=3) by the haplotype, pick the window with most outlier haplotypes
# (robust z within ancestry >=5 and |shift|>=0.20 vs ancestry median). Test in half Y: count outliers in that window (Y-only median/MAD). Both directions pooled.
# usage: python 126b_hap_outliers.py J0 J1 TAG   (locus list positions J0..J1)
import os,sys,glob,time,importlib.util,numpy as np,pandas as pd
J0=int(sys.argv[1]); J1=int(sys.argv[2]); TAG=sys.argv[3]
D=os.path.dirname(os.path.abspath(__file__))+'/'; R=D+'outputs/cpg_all/hap_rows2/'
CAP=float(os.environ.get('CAP','1.0')); SHUF=int(os.environ.get('SHUF','0')); ZT=5.0; DT=0.20; SIG=0.03; WS=(5,8,12); MING=50; MINHAP=100
sys.argv=['x','10','1']
spec=importlib.util.spec_from_file_location('m103',D+'103_cpg_person_level_window_free.py'); m=importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
pers=np.array(m.setup()['pers']); NPER=len(pers)
anc=pd.read_csv(glob.glob(os.path.expanduser('~/workspace/vwb-aou-datasets-controlled-v9/')+'v9/wgs/short_read/snpindel/aux/ancestry/ancestry_preds.tsv')[0],sep=chr(9))
amap=dict(zip(anc.research_id.astype(str),anc.ancestry_pred)); GR=['afr','amr','eas','eur','sas']
pg=np.array([GR.index(amap[str(p)]) if amap.get(str(p)) in GR else -1 for p in pers]); ph=(np.arange(NPER)%2)
ix=np.load(D+'outputs/cpg_all/hap_rows2_index.npz'); files=ix['files']; ST=ix['starts']; EN=ix['ends']
mm=[np.load(R+f,mmap_mode='r') for f in files]
loci=pd.read_csv(D+'outputs/fig1/outlier_calls_v4.csv').idx.values.astype(int)[J0:J1]
def robust(v):
    c=np.median(v); return c,max(1.4826*np.median(np.abs(v-c)),SIG)
def stats(mean,cov,hg,sel,w,ce):
    # coverage-aware z: sd_i = sqrt(tau^2 + se_i^2); se_i^2=(m(1-m)+0.01)/ce_i with ce_i = mean reads per CpG in the window (calls from one read are correlated);
    # tau^2 = max((1.4826*MAD)^2 - median(se^2), 0) = between-haplotype spread after removing sampling noise
    z=np.full(len(mean),np.nan); dl=z.copy()
    for gi in range(5):
        mk=sel&cov&(hg==gi)
        if mk.sum()<MING: continue
        mu=mean[mk]; m=np.median(mu); mad=1.4826*np.median(np.abs(mu-m)); se2=(m*(1-m)+0.01)/np.maximum(ce[mk],1.0)
        tau2=max(mad**2-np.median(se2),0.0); sd=np.sqrt(tau2+se2); dl[mk]=mu-m; z[mk]=dl[mk]/sd
        if ((np.abs(z[mk])>=ZT)&(np.abs(dl[mk])>=DT)).mean()>CAP: z[mk]=np.nan; dl[mk]=np.nan
    return dl,z
rows=[];orow=[];t0=time.time()
for jj,j in enumerate(loci):
    parts=[mm[f][ST[f,j]:EN[f,j]] for f in range(len(mm)) if EN[f,j]>ST[f,j]]
    if not parts: continue
    a=np.concatenate(parts); a=a[(a['h']==1)|(a['h']==2)]
    if len(a)==0: continue
    hid=a['p'].astype(np.int64)*2+(a['h']-1); uh,hi=np.unique(hid,return_inverse=True)
    up,ci=np.unique(a['pos'],return_inverse=True); nc=len(up)
    if nc<5: continue
    cov=np.zeros((len(uh),nc),np.float32); nm=np.zeros_like(cov); cov[hi,ci]=a['cov']; nm[hi,ci]=a['nm']
    P=(uh//2).astype(int); hg=pg[P]; hf=ph[P]
    if SHUF>0:  # null: within ancestry, shuffle each CpG column's (cov,nm) pairs across haplotypes -> keeps per-CpG marginals + coverage, destroys coordinated multi-CpG shifts on one haplotype
        rs=np.random.RandomState(SHUF*100003+int(j))
        for gi in range(5):
            rws=np.where(hg==gi)[0]
            for c in range(nc):
                pr=rws[cov[rws,c]>0]
                if len(pr)<2: continue
                perm=rs.permutation(len(pr)); cvc=cov[pr,c].copy(); nmc=nm[pr,c].copy(); cov[pr,c]=cvc[perm]; nm[pr,c]=nmc[perm]
    pres=(cov>0).astype(np.int32); cc=np.cumsum(np.pad(pres,((0,0),(1,0))),1); cs=np.cumsum(np.pad(cov,((0,0),(1,0))),1); ns=np.cumsum(np.pad(nm,((0,0),(1,0))),1)
    res={}
    for X,Y in ((0,1),(1,0)):
        best=None
        for W in WS:
            if nc<W: continue
            allc=(cc[:,W:]-cc[:,:-W])==W; sc=cs[:,W:]-cs[:,:-W]; sn=ns[:,W:]-ns[:,:-W]; mean=np.where(allc,sn/np.maximum(sc,1),np.nan)
            for s0 in range(nc-W+1):
                cv=allc[:,s0]; 
                if (cv&(hf==X)).sum()<MINHAP: continue
                dl,z=stats(mean[:,s0],cv,hg,hf==X,W,sc[:,s0]/W); k=int(((np.abs(z)>=ZT)&(np.abs(dl)>=DT)).sum())
                if best is None or k>best[0]: best=(k,W,s0)
        if best is None: continue
        k0,W,s0=best; allc=(cc[:,W:]-cc[:,:-W])==W; sc=cs[:,W:]-cs[:,:-W]; sn=ns[:,W:]-ns[:,:-W]; mean=np.where(allc,sn/np.maximum(sc,1),np.nan)
        cv=allc[:,s0]; dl,z=stats(mean[:,s0],cv,hg,hf==Y,W,sc[:,s0]/W); o=(np.abs(z)>=ZT)&(np.abs(dl)>=DT); nY=int(np.isfinite(z).sum())
        res[(X,Y)]=(k0,W,s0,int(o.sum()),nY,int((o&(dl>0)).sum()),int((o&(dl<0)).sum()))
        for h in np.where(o)[0]: orow.append((j,X,P[h],int(uh[h]%2)+1,float(dl[h]),float(z[h])))
    for (X,Y),v in res.items(): rows.append((j,X,Y,nc)+v)
    if jj%50==0: print(jj,len(loci),round(time.time()-t0),flush=True)
O=pd.DataFrame(rows,columns=['idx','X','Y','n_cpg','k_disc','W','s0','k_test','n_test','k_up','k_dn'])
H=pd.DataFrame(orow,columns=['idx','disc','pi','hap','delta','z'])
O.to_csv(D+'outputs/cpg_all/hapoutN_%s_loci_INTERNAL.csv'%TAG,index=False); H.to_csv(D+'outputs/cpg_all/hapoutN_%s_haps_INTERNAL.csv'%TAG,index=False)
print('loci rows',len(O),'test outliers',int(O.k_test.sum()),'of',int(O.n_test.sum()),'sec',round(time.time()-t0),flush=True); print('done126b',flush=True)
