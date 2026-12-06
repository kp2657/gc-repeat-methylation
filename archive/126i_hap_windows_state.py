#!/usr/bin/env python3
# 126f: all-window table, NO halves, W 5..12; window-free methylation-first outlier calls per locus, cross-fit by person halves.
# Per half X (discovery): among sliding windows of W in (5,8,12) consecutive flank CpGs covered (cov>=3) by the haplotype, pick the window with most outlier haplotypes
# (robust z within ancestry >=5 and |shift|>=0.20 vs ancestry median). Test in half Y: count outliers in that window (Y-only median/MAD). Both directions pooled.
# usage: python 126b_hap_outliers.py J0 J1 TAG   (locus list positions J0..J1)
import os,sys,glob,time,importlib.util,numpy as np,pandas as pd
J0=int(sys.argv[1]); J1=int(sys.argv[2]); TAG=sys.argv[3]
D=os.path.dirname(os.path.abspath(__file__))+'/'; R=D+'outputs/cpg_all/hap_rows2/'
CAP=float(os.environ.get('CAP','1.0')); SHUF=int(os.environ.get('SHUF','0')); ZT=5.0; DT=0.20; SIG=0.03; WS=(5,8,12); MING=50; MINHAP=100
sys.argv=['x','10','1']
pers=np.array([int(l.strip()) for l in open(D+'outputs/cpg_all/persons_copy_from_home.txt')]); NPER=len(pers)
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
        fr=((np.abs(z[mk])>=ZT)&(np.abs(dl[mk])>=DT)).mean(); MX[0]=max(MX[0],fr)
        if ((np.abs(z[mk])>=ZT)&(np.abs(dl[mk])>=DT)).mean()>CAP: z[mk]=np.nan; dl[mk]=np.nan
    return dl,z
LV=(0.3,0.4,0.5,0.7)
def GRID(dl,z,mu):
    mh=mu-dl; r=[]
    with np.errstate(invalid='ignore'):
        for L in LV: r.append(int(((mh<=0.1)&(mu>=L)).sum()))
        for L in LV: r.append(int(((mh>=0.9)&(mu<=1-L)).sum()))
        r.append(int(((mh>0.1)&(mh<0.9)&(np.abs(z)>=5)&(np.abs(dl)>=0.2)).sum()))
        r+=[int((mh<=0.1).sum()),int((mh>=0.9).sum()),int(((mh>0.1)&(mh<0.9)).sum())]
    return tuple(r)
rows=[];orow=[];WR=[];MX=[0.0];t0=time.time()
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
    sel_all=np.ones(len(uh),bool)
    for W in range(5,13):
        if nc<W: continue
        allc=(cc[:,W:]-cc[:,:-W])==W; sc=cs[:,W:]-cs[:,:-W]; sn=ns[:,W:]-ns[:,:-W]; mean=np.where(allc,sn/np.maximum(sc,1),np.nan)
        for s0 in range(nc-W+1):
            cv=allc[:,s0]
            if cv.sum()<MINHAP: continue
            MX[0]=0.0
            dl,z=stats(mean[:,s0],cv,hg,sel_all,W,sc[:,s0]/W); o=(np.abs(z)>=ZT)&(np.abs(dl)>=DT)
            WR.append((j,nc,W,s0,int(o.sum()),int(np.isfinite(z).sum()),float(np.abs(z[o]).sum()),int((o&(dl>0)).sum()),float(np.nanmedian(mean[cv,s0])),float(1.4826*np.nanmedian(np.abs(mean[cv,s0]-np.nanmedian(mean[cv,s0])))),float((sc[cv,s0]/W).mean()),float(MX[0]))+GRID(dl,z,mean[:,s0]))
    if jj%50==0: print(jj,len(loci),round(time.time()-t0),flush=True)
pd.DataFrame(WR,columns=['idx','n_cpg','W','s0','k','n','sumz','k_up','med','mad','ce','maxf']+['g%d'%int(L*100) for L in LV]+['l%d'%int(L*100) for L in LV]+['kmid','n_unm','n_met','n_mid']).to_csv(D+'outputs/cpg_all/hapoutS_%s_win_INTERNAL.csv'%TAG,index=False)
print('done126f windows',len(WR),'loci',len(set(r[0] for r in WR)))
