
# 173 (v2): unified locus bucketing. Shape rule = the agreed 25 Nov rule applied unchanged to cross-fit REGION means per allele (equal-weight constrained logistic on length-level means: lengths in repeat units with >=3 alleles, >=6 levels, >=3 levels each side of the inflection; well fit R2>=0.5 and SNR>=3; step-off if concentration>=4 else graded; else unclassified). BIC step-vs-line was tried 25 Nov and discarded.
# Buckets: outlier / step-off / graded / mixed / unshaped (region called, poor fit or too few lengths) / null / not testable. tau = minimum fraction of alleles beyond the inflection for a step to count as step-off (else outlier-like); provisional, reported at several values.
import os,glob,pickle,json,numpy as np,pandas as pd
from scipy.optimize import least_squares
P=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/');O=P+'outputs/';CA=O+'cpg_all/';R=O+'run_2026-12-01/'
EFF=float(os.environ.get('EFF','0.05'));TAU=float(os.environ.get('TAU','0.10'));TAUS=[0.05,0.10,0.20,0.30]
bed=[l.rstrip().split(chr(9)) for l in open(P+'inputs/trgt_v2/adv12034.trgt.bed')]
def mlen(j): return len(bed[j][3].split('MOTIFS=')[1].split(';')[0].split(',')[0])
def load(pre):
    fs=[f for f in sorted(glob.glob(CA+pre+'_s*_INTERNAL.csv')) if 'alleles' not in f]
    return pd.concat([pd.read_csv(f) for f in fs]).drop_duplicates('idx') if fs else None
def bh(p):
    o=np.argsort(p);r=np.empty(len(p));r[o]=np.arange(1,len(p)+1);q=p*len(p)/r;qs=np.minimum.accumulate(q[o][::-1])[::-1];out=np.empty(len(p));out[o]=np.minimum(qs,1);return out
def logi(p,x): return p[0]+(p[1]-p[0])/(1+np.exp(-(x-p[2])/p[3]))
def shape(j,dd):
    u=np.round(np.asarray(dd['L'],float)/mlen(j)).astype(int);m=np.asarray(dd['rm'],float);k=np.isfinite(m)&(u>0);u=u[k];m=m[k]
    df=pd.DataFrame({'l':u,'m':m,'n':1}).groupby('l').agg(m=('m','mean'),n=('n','sum'));df=df[df.n>=3]
    out=dict(n_len=len(df),n_alleles=int(len(u)))
    if len(df)<6: out['cls']='too_few_lengths';return out
    x=df.index.values.astype(float);y=df.m.values;N=len(x);MS=3
    if N<2*MS+2: out['cls']='too_few_lengths';return out
    Rg=x.max()-x.min();gap=np.median(np.diff(x));xl=x[MS-1]+0.5*gap;xh=x[N-MS]-0.5*gap
    if xh<=xl: out['cls']='too_few_lengths';return out
    tot=((y-y.mean())**2).sum();best=None
    for q in np.linspace(0.1,0.9,7):
        for sc in (0.03,0.1,0.3):
            p0=[y[:MS].mean(),y[-MS:].mean(),xl+q*(xh-xl),max(sc*Rg,Rg/200)]
            try: f=least_squares(lambda p:(y-logi(p,x)),p0,bounds=([0,0,xl,Rg/200],[1,1,xh,2*Rg]),loss='soft_l1',f_scale=0.02)
            except Exception: continue
            c=((y-logi(f.x,x))**2).sum()
            if best is None or c<best[0]: best=(c,f.x)
    if best is None: out['cls']='fit_failed';return out
    c,p=best;gx=np.linspace(x.min(),x.max(),400);cu=logi(p,gx);dd_=np.gradient(cu,gx);dm=cu[-1]-cu[0]
    conc=np.abs(dd_).max()*Rg/max(abs(dm),1e-9);r2u=1-c/max(tot,1e-12);snr=abs(p[1]-p[0])/max(np.sqrt(c/N),1e-9);ok=(r2u>=0.5)and(snr>=3)
    out.update(conc=float(conc),r2u=float(r2u),snru=float(snr),infl=float(p[2]),frac_beyond=float((u>p[2]).mean()),change=float(p[1]-p[0]),cls=('step_off' if ok and conc>=4 else ('graded' if ok else 'unclassified')))
    return out
loci=pd.read_csv(R+'loci_12020.csv').idx.astype(int).tolist();scanned=set(pd.read_csv(R+'loci_scanned.csv').idx.astype(int))
reg=load('mix170h');ol=load('ovn_strat_all')
if ol is not None: ol=ol.copy();ol['bh']=bh(ol.pperm.values)
sh={}
for f in sorted(glob.glob(CA+'mix170h_s*_alleles_INTERNAL.pkl')):
    for j,dd in pickle.load(open(f,'rb')).items():
        try: sh[j]=shape(j,dd)
        except Exception as ex: sh[j]=dict(cls='error',note=repr(ex)[:60])
regd=reg.set_index('idx') if reg is not None else None;old=ol.set_index('idx') if ol is not None else None
rows=[]
for j in loci:
    r=dict(idx=j,scanned=j in scanned,outlier_tested=bool(old is not None and j in old.index),region_tested=bool(regd is not None and j in regd.index and 'called' in regd.columns and pd.notna(regd.loc[j,'nhap'])))
    r['outlier_hit']=bool(r['outlier_tested'] and old.loc[j,'bh']<0.05);r['outlier_p']=float(old.loc[j,'pperm']) if r['outlier_tested'] else np.nan
    r['region_called']=bool(r['region_tested'] and regd.loc[j,'called']==True and min(abs(regd.loc[j,'betaA']),abs(regd.loc[j,'betaB']))>=EFF)
    if r['region_tested']: r['region_n']=int(regd.loc[j,'regA_n']) if r['region_called'] else 0
    if j in sh: r.update({('shape_'+k if k=='cls' else k):v for k,v in sh[j].items()});r['region_sign']=float(regd.loc[j,'regA_sign'])
    rows.append(r)
T=pd.DataFrame(rows)
def bucket(r,tau):
    called=r['region_called'];hit=r['outlier_hit'];sc=r.get('shape_cls',None)
    if called:
        if sc=='step_off':
            common=r.get('frac_beyond',np.nan)>=tau
            if hit: return 'mixed' if common else 'outlier'
            return 'step-off' if common else 'outlier-like (region only)'
        if sc=='graded': return 'mixed' if hit else 'graded'
        return 'outlier' if hit else 'unshaped (called, poor fit or few lengths)'
    if hit: return 'outlier'
    if r['region_tested'] or r['outlier_tested']: return 'null'
    return 'not testable'
for tau in TAUS: T['bucket_tau%02d'%int(tau*100)]=[bucket(r,tau) for _,r in T.iterrows()]
T['bucket']=T['bucket_tau%02d'%int(TAU*100)];T.to_csv(R+'locus_buckets_mix170h.csv',index=False,na_rep='')
L=['# Unified locus buckets (provisional)','','start set %d variable loci; scanned %d; outlier-tested %d; region-tested %d; region called %d; outlier hits %d'%(len(T),T.scanned.sum(),T.outlier_tested.sum(),T.region_tested.sum(),T.region_called.sum(),T.outlier_hit.sum()),'','Shape = agreed 25 Nov logistic rule on cross-fit region means (R2>=0.5, SNR>=3, concentration>=4 = step-off). tau = fraction of alleles beyond the inflection required for a step to be step-off rather than outlier-like (default %.2f).'%TAU,'']
tb=pd.DataFrame({('tau%.2f'%t):T['bucket_tau%02d'%int(t*100)].value_counts() for t in TAUS}).fillna(0).astype(int);L+=['## Bucket counts by tau','',tb.to_markdown(),'']
if 'shape_cls' in T:
    c=T[T.region_called];L+=['## Shape class among region-called loci','',str(c.shape_cls.value_counts().to_dict()),'']
    if 'frac_beyond' in c: L+=['fraction of alleles beyond the inflection (step-off fits), quantiles 10/25/50/75/90: '+str(c[c.shape_cls=='step_off'].frac_beyond.quantile([.1,.25,.5,.75,.9]).round(3).to_dict()),'']
    L+=['outlier hits that are also region-called: %d of %d'%((T.outlier_hit&T.region_called).sum(),T.outlier_hit.sum()),'']
open(R+'BUCKETS_mix170h.md','w').write(chr(10).join(L));print('buckets ok',len(T))
