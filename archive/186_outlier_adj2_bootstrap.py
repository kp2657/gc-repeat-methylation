#!/usr/bin/env python3
# 136a: allele-level length enrichment of kept methylation-outlier calls. Unit = haplotype (allele) with its own TRGT length and its own kept call (run135k).
# Allele lengths per person: homozygous (gap<=3 motif units) -> both = long; heterozygous -> TRGT long length goes to the haplotype with longer read-based length (l1 vs l2), short to the other; equal read length -> person dropped.
# Statistic: min over tail levels of hypergeometric sf for called alleles in the top-q tail of pooled allele lengths. Null: permute persons' (len1,len2) pairs within ancestry strata (calls fixed). Sequential Besag-Clifford stop.
import os,importlib.util,numpy as np,pandas as pd
from scipy.stats import hypergeom

def adjtest(X,Y,levels,N):
    # v2 (186): a-priori tail = alleles beyond the rare gap (largest gap between adjacent distinct lengths with <=1% of alleles beyond it).
    # D = observed tail calls - tail calls expected from a weighted logistic fit of call on log length in the bulk, extrapolated.
    # person-clustered bootstrap (rows of X/Y are persons): p_boot=(1+#(D_b<=0))/(B+1); D_lo = 5th percentile of D_b.
    # returned in the 6 slots: thr, n_tail, k_tail, exp_tail, p_boot, D_lo.
    NAN=(np.nan,0,0,np.nan,np.nan,np.nan)
    try:
        from sklearn.linear_model import LogisticRegression
        Xf=np.asarray(X,float).ravel();Yf=np.asarray(Y,bool).ravel();n=len(Xf)//2
        u,inv=np.unique(Xf,return_inverse=True);cnt=np.array([(Xf>x).sum() for x in u])/len(Xf)
        cand=[i for i in range(len(u)-1) if 0<cnt[i]<=0.01]
        if not cand: return NAN
        g,i=max((u[i+1]-u[i],i) for i in cand);thr=u[i];tl=u>thr;bl=~tl
        pid=np.arange(len(Xf))//2;ntail=int((Xf>thr).sum())
        if ntail<3 or bl.sum()<3: return (thr,ntail,int(Yf[Xf>thr].sum()),np.nan,np.nan,np.nan)
        z=np.log(u);zb=z[bl];mu,sd=zb.mean(),zb.std()
        def stat(w):
            wa=w[pid];ca=np.bincount(inv,wa*Yf,minlength=len(u));ta=np.bincount(inv,wa,minlength=len(u))
            cb=ca[bl];tb=ta[bl];ok=tb>0
            if ok.sum()<2 or cb.sum()<3 or sd<=0: return None
            zz=((zb[ok]-mu)/sd).reshape(-1,1);Xs=np.vstack([zz,zz]);ys=np.r_[np.ones(ok.sum()),np.zeros(ok.sum())];ws=np.r_[cb[ok],tb[ok]-cb[ok]]
            keep=ws>0
            if len(np.unique(ys[keep]))<2: return None
            lr=LogisticRegression(C=1e3,max_iter=300).fit(Xs[keep],ys[keep],sample_weight=ws[keep])
            pt=lr.predict_proba(((z[tl]-mu)/sd).reshape(-1,1))[:,1];e=float((ta[tl]*pt).sum());k=float(ca[tl].sum());return k,e
        o=stat(np.ones(n))
        if o is None: return (thr,ntail,int(Yf[Xf>thr].sum()),np.nan,np.nan,np.nan)
        rng=np.random.RandomState(12345);B=int(os.environ.get('ADJB','300'));Ds=[]
        for b in range(B):
            r=stat(rng.multinomial(n,np.ones(n)/n).astype(float))
            if r is not None: Ds.append(r[0]-r[1])
        if len(Ds)<0.8*B: return (thr,ntail,int(o[0]),o[1],np.nan,np.nan)
        Ds=np.array(Ds);return (thr,ntail,int(o[0]),o[1],(1+int((Ds<=0).sum()))/(len(Ds)+1),float(np.percentile(Ds,5)))
    except Exception as ex:
        return NAN

D=os.path.dirname(os.path.abspath(__file__))+'/';IN=D+'inputs/'
sp=importlib.util.spec_from_file_location('m128',D+'128a_scan_null_check_local.py'); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
SH=int(os.environ.get('SHARD','0'));NSH=int(os.environ.get('NSH','1'));H=int(os.environ.get('H','25'));BMAX=int(os.environ.get('BMAX','50000'))
NULLSEED=int(os.environ.get('NULLSEED','0'));TAG=os.environ.get('TAG','run135k_all');OUTN=os.environ.get('OUTN','enrich136')
OD=IN+'old_disk/';d=OD+'trgt_parsed/';A=OD+'cohort_v2/arrays/'
pers=[l.strip() for l in open(d+'persons.txt')];spers=[l.strip() for l in open(A+'persons.txt')];si={p:i for i,p in enumerate(spers)};sel=np.array([si[p] for p in pers])
assert len(pers)==len(m.pers) and all(int(a)==int(b) for a,b in zip(pers[:50],m.pers[:50]))
L1=np.load(OD+'cohort_v2/arrays_hp_len/l1.npy',mmap_mode='r');L2=np.load(OD+'cohort_v2/arrays_hp_len/l2.npy',mmap_mode='r')
Lg=np.load(IN+'trgt_parsed/long_len_loci_major.npy',mmap_mode='r');Sh=np.load(IN+'trgt_parsed/short_len_loci_major.npy',mmap_mode='r')
bed=[l.rstrip().split(chr(9)) for l in open(IN+'trgt_v2/adv12034.trgt.bed')];mlen=np.array([len(b[3].split('MOTIFS=')[1].split(';')[0].split(',')[0]) for b in bed])
QS=(0.90,0.95,0.99,0.999);MINM=(10,10,10,8)
c=pd.read_csv(D+'outputs/cpg_all/'+TAG+'_calls_INTERNAL.csv');cp=c.groupby('idx').person.nunique();loci=sorted(cp.index[cp>=3])
if os.environ.get('LOCI'): loci=[int(v) for v in os.environ['LOCI'].split(',')]
loci=loci[SH::NSH];rng=np.random.RandomState(8000+SH);out=[]
cg=c[['idx','person','hap']].drop_duplicates();g=dict(list(cg.groupby('idx')))
DECOY=int(os.environ.get('DECOY','0'));gmap={}
if DECOY:
    keys_=sorted(g);pr_=np.random.RandomState(DECOY).permutation(len(keys_));gmap={keys_[i]:keys_[pr_[i]] for i in range(len(keys_))}
for j in loci:
    lo=np.asarray(Lg[j],float);sh=np.asarray(Sh[j],float);r1=np.asarray(L1[:,j],float)[sel];r2=np.asarray(L2[:,j],float)[sel]
    base=np.isfinite(lo)&np.isfinite(sh)&np.isfinite(r1)&np.isfinite(r2)&(lo>0)&(m.pg>=0);gap=(lo-sh)>3*mlen[j]
    drop=int((base&gap&(r1==r2)).sum());ok=base&(~gap|(r1!=r2));ix=np.where(ok)[0];n=len(ix)
    if n<50: continue
    X=np.where(gap[ix][:,None],np.where((r1[ix]>r2[ix])[:,None],np.stack([lo[ix],sh[ix]],1),np.stack([sh[ix],lo[ix]],1)),np.stack([lo[ix],lo[ix]],1))
    if NULLSEED:
        rs_=np.random.RandomState(NULLSEED*100003+j);stt=np.asarray(m.pg)[ix];pm=np.arange(n)
        for s_ in np.unique(stt):
            w_=np.where(stt==s_)[0];pm[w_]=rs_.permutation(w_)
        X=X[pm]
    Y=np.zeros((n,2),bool);pos={p:i for i,p in enumerate(ix)};gj=g.get(gmap.get(j,j),cg.iloc[0:0])
    for p,h in zip(gj.person.values,gj.hap.values):
        k=pos.get(int(p))
        if k is not None and h in (1,2): Y[k,int(h)-1]=True
    K=int(Y.sum());kp=int(Y.any(1).sum())
    if kp<3: continue
    x=X.ravel();N=len(x);levels=[]
    for q,mn in zip(QS,MINM):
        t=np.quantile(x,q);mm_=int((x>=t).sum())
        if mm_<mn: continue
        kk=np.arange(0,min(K,mm_)+1);levels.append((t,hypergeom.sf(kk-1,N,K,mm_)))
    if not levels: continue
    def stat(Xp): return min(tab[min(int(((Xp>=t)&Y).sum()),len(tab)-1)] for t,tab in levels)
    o=stat(X);ADJ=adjtest(X,Y,levels,N);st=m.pg[ix];idx_by=[np.where(st==s)[0] for s in np.unique(st)];ge=0;b=0
    while b<BMAX and ge<H:
        Xp=X.copy()
        for ii in idx_by: Xp[ii]=X[ii][rng.permutation(len(ii))]
        ge+=stat(Xp)<=o;b+=1
    out.append((int(j),kp,K,n,drop,o,(ge+1)/(b+1),b,len(idx_by),*ADJ))
pd.DataFrame(out,columns=['idx','ncalled_persons','ncalled_alleles','npersons','n_het_dropped','pobs','pperm','B','nstrata','t_star','n_tail','k_tail','exp_tail','p_adj','p_adj_bonf']).to_csv(D+'outputs/cpg_all/%s_s%d_INTERNAL.csv'%(OUTN,SH),index=False)
print('done',SH,len(out))
