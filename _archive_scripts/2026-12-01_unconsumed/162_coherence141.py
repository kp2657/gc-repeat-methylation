# 162: coherence of calls across all BH<0.05 loci (unit = allele). Execs the data-loading head of 153b.
import os,sys,warnings
warnings.filterwarnings('ignore')
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/')
src=open(HERE+'153b_fig3v12_B.py').read()
cut=src.split('from matplotlib.colors import LinearSegmentedColormap')[0]
exec(cut,globals())
from multiprocessing import Pool
hits=en[en.bh<0.05].idx.astype(int).tolist()
beta=ti.drop_duplicates('idx').set_index('idx').beta.to_dict()
pipr=cl.drop_duplicates('idx').set_index('idx').pip_rep.to_dict()
def work(j):
    try:
        uh,up,f,hg,isal=matrix(j)
        kc=K[K.idx==j]
        g=int(kc.grp.mode()[0]); kc=kc[kc.grp==g]
        pos={h:i for i,h in enumerate(uh)}
        runs={}
        for p_,h_,s_,e_ in zip(kc.person,kc.hap,kc.start,kc.end):
            q_=int(p_)*2+int(h_)-1
            if q_ in pos: runs.setdefault(pos[q_],[]).append((s_,e_))
        called=sorted(runs)
        if len(called)<2: return dict(idx=j,n_called=len(called),err='few')
        cov=np.zeros(len(up)); ixs_={}
        for a in called:
            m_=np.zeros(len(up),bool)
            for s_,e_ in runs[a]: m_|=(up>=s_)&(up<=e_)
            ixs_[a]=np.where(m_)[0]; cov[m_]+=1
        cov/=len(called)
        rng=np.random.default_rng(j); cs=called if len(called)<=60 else [int(v) for v in rng.choice(called,60,replace=False)]
        jac=[]
        for ii in range(len(cs)):
            A=set(ixs_[cs[ii]].tolist())
            for kk in range(ii+1,len(cs)):
                B=set(ixs_[cs[kk]].tolist()); jac.append(len(A&B)/max(len(A|B),1))
        cvr=np.isfinite(f).sum(1)>=5
        refm=np.where((hg==g)&cvr&isal)[0]; refm=np.setdiff1d(refm,np.array(called))
        if len(refm)>500: refm=rng.choice(refm,500,replace=False)
        sup=[];sgn=[];dif=[]
        dd_=1 if beta.get(j,0)>0 else -1
        for a in called:
            ix=ixs_[a]
            if len(ix)==0 or not np.isfinite(f[a,ix]).any(): continue
            mi=np.nanmean(f[a,ix]); R=np.nanmean(f[refm][:,ix],axis=1); R=R[np.isfinite(R)]
            if len(R)<20: continue
            sup.append(2*min((R>=mi).mean(),(R<=mi).mean())<0.05); sgn.append(np.sign(mi-np.median(R))==dd_); dif.append((mi-np.median(R))*dd_)
        return dict(idx=j,n_called=len(called),n_scored=len(sup),peak_cov=float(cov.max()),med_jaccard=float(np.median(jac)) if jac else np.nan,frac_outside_ref=float(np.mean(sup)) if sup else np.nan,frac_dir=float(np.mean(sgn)) if sgn else np.nan,med_inrun_diff=float(np.median(dif)) if dif else np.nan,pip_rep=pipr.get(j,np.nan),err='')
    except Exception as e:
        return dict(idx=j,err=repr(e)[:80])
if __name__=='__main__':
    import time; t0=time.time()
    with Pool(8) as P_: res=P_.map(work,hits,chunksize=2)
    df=pd.DataFrame(res); df.to_csv(CA+'coherence141_INTERNAL.csv',index=False); print('DONE',len(df),'secs',int(time.time()-t0),'errs',int((df.err!='').sum()))
