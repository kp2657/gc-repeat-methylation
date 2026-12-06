
import os,sys,numpy as np,pandas as pd
from scipy.stats import norm,t as tdist
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/'); sys.path.insert(0,HERE); from config import OUT
O=OUT+'fig1/'; G=['afr','eur','amr','eas','sas']
def bh(p):
    p=np.asarray(p); o=np.argsort(p); r=np.empty(len(p)); n=len(p); q=p[o]*n/np.arange(1,n+1); q=np.minimum.accumulate(q[::-1])[::-1]; r[o]=np.minimum(q,1); return r
def meta(fn,use_t,floor=0.01):
    d=pd.read_csv(O+fn); d['rng']=(d.len_p95-d.len_p05).clip(lower=1e-9); d['eff']=d.beta*d.rng
    if use_t:
        d['p']=2*tdist.sf(d.z.abs(),d.df); d['zt']=np.sign(d.z)*pd.Series(np.minimum(norm.isf(d.p.values/2),38.0),index=d.index); d['z_use']=d.zt
    else: d['z_use']=d.z
    d['se_eff']=(d.eff.abs()/d.z_use.abs().clip(lower=1e-9)).where(d.z_use.abs()>1e-9, d.se*d.rng)
    d=d[np.isfinite(d.se_eff)&(d.se_eff>0)]
    n=d.groupby('idx').anc.nunique(); keep=n[n>=2].index; d=d[d.idx.isin(keep)]
    d['w']=1/d.se_eff**2; g=d.groupby('idx')
    m=pd.DataFrame({'eff_m':g.apply(lambda x:(x.w*x.eff).sum()/x.w.sum()),'se_m':g.apply(lambda x:1/np.sqrt(x.w.sum())),'k':g.size(),
        'n_pos':g.apply(lambda x:int((x.z_use>2).sum())),'n_neg':g.apply(lambda x:int((x.z_use<-2).sum()))})
    m['z_m']=m.eff_m/m.se_m; m['q0']=bh(2*norm.sf(m.z_m.abs().clip(upper=38)))
    m['agree']=(np.maximum(m.n_pos,m.n_neg)>=2)&(np.minimum(m.n_pos,m.n_neg)==0)
    m['rep']=(m.q0<0.05)&(m.eff_m.abs()>=floor)&m.agree
    return m,d
new,nd=meta('allele_anc_all_cr2.csv',True); print('NEW testable',len(new),'sig',int((new.q0<0.05).sum()),'floor',int(((new.q0<0.05)&(new.eff_m.abs()>=0.01)).sum()),'rep',int(new.rep.sum()))
print('groups fit per locus new',nd.groupby('idx').anc.nunique().value_counts().sort_index().to_dict(),'| per-group fits',nd.anc.value_counts().to_dict())
new.to_csv(O+'allele_anc_meta_cr2.csv'); nd.to_csv(O+'allele_anc_all_cr2_t.csv',index=False)
print('lambda new (median z^2/0.4549 per group)',nd.groupby('anc').z.apply(lambda x:float(np.median(x**2)/0.4549)).round(2).to_dict())
