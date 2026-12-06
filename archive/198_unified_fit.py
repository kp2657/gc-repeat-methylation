# 198 unified four-model fit on per-allele REGION methylation vs length (units). Models: flat/independent, graded (linear in length), step (single cut, >=5% alleles each side), outlier (Fig1 length-outlier tail vs rest). Best by BIC; significance by permuted-length null of max dBIC (selection inside null); BH across loci. Caveat: permutes lengths across alleles within locus (ignores person/ancestry structure); person-level permutation is a later refinement.
import os,glob,pickle,sys,numpy as np,pandas as pd
P=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/');O=P+'outputs/';CA=O+'cpg_all/';R=O+'run_2026-12-01/'
B=int(os.environ.get('B','0'));EFF=float(os.environ.get('EFF','0.05'));MINLV=int(os.environ.get('MINLV','3'));ONLY=[int(x) for x in os.environ.get('ONLY','').split(',') if x];TAG=os.environ.get('TAG','full');SIG=os.environ.get('SIG','1')=='1';SEED=int(os.environ.get('SEED','1'))
bed=[l.rstrip().split(chr(9)) for l in open(P+'inputs/trgt_v2/adv12034.trgt.bed')]
def mlen(j): return len(bed[j][3].split('MOTIFS=')[1].split(';')[0].split(',')[0])
def tailmask(Lbp):
    L=np.asarray(Lbp,float);p90=np.percentile(L,90);t=np.zeros(len(L),bool)
    if p90>0: t|=L>=10*p90
    med=np.median(L);u=np.unique(L[L>med])
    if len(u)>=2:
        iqr=max(np.subtract(*np.percentile(L,[75,25])),1.0);g=np.diff(u);i=int(np.argmax(g))
        if g[i]>=10*iqr:
            tt=L>u[i]
            if 3<=tt.sum()<=0.05*len(L): t|=tt
    return t if t.sum()>=3 else np.zeros(len(L),bool)
def fit(x,m,lv,K,tail,minside):
    n=len(m);mb=m.mean();rss0=((m-mb)**2).sum()
    if rss0<=1e-12: return None
    cnt=np.bincount(lv,minlength=K).astype(float);sm=np.bincount(lv,weights=m,minlength=K);res={}
    xs=np.bincount(lv,weights=x,minlength=K)/np.maximum(cnt,1)
    nlev=int((cnt>3).sum())
    if nlev>=MINLV:
        xc=x-x.mean();sxx=(xc**2).sum()
        if sxx>0:
            sxy=(xc*(m-mb)).sum();res['graded']=(sxy**2/sxx,2,sxy/sxx*(np.percentile(x,95)-np.percentile(x,5)))
        cc=np.cumsum(cnt)[:-1];cs=np.cumsum(sm)[:-1];ok=(cc>=minside*n)&(n-cc>=minside*n)
        if ok.any():
            ml=cs[ok]/cc[ok];mr=(sm.sum()-cs[ok])/(n-cc[ok]);d=cc[ok]*(ml-mb)**2+(n-cc[ok])*(mr-mb)**2;k=int(np.argmax(d));res['step']=(d[k],3,mr[k]-ml[k])
    nt=int(tail.sum())
    if nt>=3 and nt<n:
        mt=m[tail].mean();mr_=m[~tail].mean();res['outlier']=(nt*(mt-mb)**2+(n-nt)*(mr_-mb)**2,2,mt-mr_)
    if not res: return None
    out={}
    for k,(d,kp,eff) in res.items():
        out[k]=(n*np.log(rss0/max(rss0-d,1e-12))-(kp-1)*np.log(n),eff)
    return out
def run(j,dd,rng):
    Lbp=np.asarray(dd['L'],float);m=np.asarray(dd['rm'],float);u=np.round(Lbp/mlen(j));k=np.isfinite(m)&(u>0);Lbp=Lbp[k];m=m[k];u=u[k];n=len(m)
    row=dict(idx=j,n_alleles=n)
    if n<50: row['cls']='not_testable';return row
    uu,lv=np.unique(u,return_inverse=True);K=len(uu);tail=tailmask(Lbp)
    row.update(n_len=K,n_len_gt3=int((np.bincount(lv)>3).sum()),tail_n=int(tail.sum()))
    ob=fit(u,m,lv,K,tail,0.05)
    if ob is None: row['cls']='independent_flat' if m.std()<1e-9 else 'not_testable';return row
    best=max(ob,key=lambda q:ob[q][0]);T=ob[best][0];row.update(best=best,dbic=float(T),eff=float(ob[best][1]),r2=float(1-np.exp(-T/n)))
    for q in ('graded','step','outlier'): row['dbic_'+q]=float(ob[q][0]) if q in ob else np.nan
    srt=sorted([v[0] for v in ob.values()],reverse=True);row['margin']=float(srt[0]-srt[1]) if len(srt)>1 else np.nan
    if B==0: return row
    cnt=0
    for b in range(B):
        pm=rng.permutation(n);r=fit(u[pm],m,lv[pm],K,tail[pm],0.05)
        # permuting u,lv,tail jointly (lengths shuffled vs methylation); bincount structure is recomputed inside fit
        if r is not None and max(v[0] for v in r.values())>=T: cnt+=1
    row['p']=(1+cnt)/(1+B);return row
if __name__=='__main__':
    rng=np.random.default_rng(SEED);rows=[]
    if SIG:
        bk=pd.read_csv(R+'locus_buckets_mix170h.csv');hit=set(bk[(bk.region_called==True)|(bk.outlier_hit==True)].idx.astype(int))|set(ONLY);ONLY=sorted(hit);print('hit set',len(ONLY),flush=True);fs=sorted(glob.glob(CA+'mix170h_s*_alleles_INTERNAL.pkl'))
    for f in fs:
        for j,dd in pickle.load(open(f,'rb')).items():
            if ONLY and j not in ONLY: continue
            try: rows.append(run(j,dd,rng))
            except Exception as ex: rows.append(dict(idx=j,cls='error',note=repr(ex)[:80]))
        print(os.path.basename(f),len(rows),flush=True)
    d=pd.DataFrame(rows);d.to_csv(R+'unified_fit_'+TAG+'_INTERNAL.csv',index=False);print('DONE',len(d),flush=True)
