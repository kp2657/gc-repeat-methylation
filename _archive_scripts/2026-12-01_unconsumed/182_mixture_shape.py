# 182: mixture-aware shape test on allele-level flank methylation (rm) vs length in repeat units.
# graded model: mean logistic in u, common sd (5 params). switch model: fraction pi(u)=pimax*sigmoid((u-c)/w) of alleles switched to N(mu1,s1), rest N(mu0,s0) (7 params).
# call: switch if dBIC=BIC_graded-BIC_switch>10; complete step if pimax>=0.9 else incomplete entrance; else graded.
import os,glob,pickle,sys,numpy as np,pandas as pd,warnings
from scipy.optimize import minimize
from multiprocessing import Pool
warnings.filterwarnings('ignore')
P=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/');O=P+'outputs/';R=O+'run_2026-12-01/'
bed=[l.rstrip().split(chr(9)) for l in open(P+'inputs/trgt_v2/adv12034.trgt.bed')]
def mlen(j): return len(bed[j][3].split('MOTIFS=')[1].split(';')[0].split(',')[0])
b=pd.read_csv(R+'locus_buckets_mix170h.csv').set_index('idx')
SEL=os.environ.get('SEL','mixed,step-off,graded,outlier').split(',')
want=set(b.index[b.bucket.isin(SEL)])|{1409,10318,3658}
def sg(x): return 1/(1+np.exp(-np.clip(x,-30,30)))
def fit(job):
    j,u,m=job
    try:
        u=u.astype(float);n=len(m);lo,hi=np.percentile(u,10),np.percentile(u,90)
        if hi-lo<3 or n<200: return dict(idx=j,ok=False)
        mu0=np.median(m[u<=np.percentile(u,50)]);mu1=np.median(m[u>=np.percentile(u,90)]);s=m.std()
        def ng(p):
            a,bb,c,lw,ls=p;mu=a+(bb-a)*sg((u-c)/np.exp(lw));sd=np.exp(ls)
            return -np.sum(-0.5*((m-mu)/sd)**2-np.log(sd))
        best=None
        for c0 in (lo+0.3*(hi-lo),lo+0.6*(hi-lo)):
            r=minimize(ng,[mu0,mu1,c0,0.0,np.log(s)],method='Nelder-Mead',options=dict(maxiter=1500,xatol=1e-4,fatol=1e-4))
            if best is None or r.fun<best.fun: best=r
        nllg=best.fun+0.5*n*np.log(2*np.pi)
        def ns(p):
            m0,l0,m1,l1,c,lw,lp=p;s0=np.exp(l0);s1=np.exp(l1);pi=sg(lp)*sg((u-c)/np.exp(lw))
            f=(1-pi)*np.exp(-0.5*((m-m0)/s0)**2)/s0+pi*np.exp(-0.5*((m-m1)/s1)**2)/s1
            return -np.sum(np.log(f+1e-300))
        bs=None
        for c0 in (lo+0.3*(hi-lo),lo+0.6*(hi-lo)):
            for lp0 in (0.0,3.0):
                r=minimize(ns,[mu0,np.log(s),mu1,np.log(s),c0,0.0,lp0],method='Nelder-Mead',options=dict(maxiter=3000,xatol=1e-4,fatol=1e-4))
                if bs is None or r.fun<bs.fun: bs=r
        nlls=bs.fun+0.5*n*0
        # graded nll uses same density form (no 2pi term inside ns), align: add n*0.5*log(2pi) to switch
        nlls=bs.fun+0.5*n*np.log(2*np.pi)
        bicg=2*nllg+5*np.log(n);bics=2*nlls+7*np.log(n)
        m0,l0,m1,l1,c,lw,lp=bs.x
        return dict(idx=j,ok=True,n=n,dBIC=bicg-bics,pimax=float(sg(lp)),mu0=m0,mu1=m1,s0=float(np.exp(l0)),s1=float(np.exp(l1)),dmu_sd=abs(m1-m0)/np.sqrt((np.exp(l0)**2+np.exp(l1)**2)/2),c=c,w=float(np.exp(lw)),gr_a=best.x[0],gr_b=best.x[1])
    except Exception as e:
        return dict(idx=j,ok=False,err=str(e)[:60])
if __name__=='__main__':
    jobs=[]
    for f in sorted(glob.glob(O+'cpg_all/mix170h_s*_alleles_INTERNAL.pkl')):
        d=pickle.load(open(f,'rb'))
        for j,dd in d.items():
            if j not in want: continue
            u=np.round(np.asarray(dd['L'],float)/mlen(j));m=np.asarray(dd['rm'],float);k=np.isfinite(m)&(u>0)
            jobs.append((j,u[k],m[k]))
    print('jobs',len(jobs),flush=True)
    with Pool(int(os.environ.get('NP','12'))) as pl: res=pl.map(fit,jobs,chunksize=1)
    r=pd.DataFrame(res).merge(b[['bucket','shape_cls']].reset_index(),on='idx',how='left')
    r['call']=np.where(~r.ok.fillna(False),'nofit',np.where(r.dBIC>10,np.where(r.pimax>=0.9,'switch_complete','switch_incomplete'),'graded'))
    r.to_csv(R+'mixture_shape_INTERNAL.csv',index=False);print('done',flush=True)
