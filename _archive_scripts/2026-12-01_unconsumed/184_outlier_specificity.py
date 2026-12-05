# 184: is the outlier-methylation signal specific to rare long outlier alleles, or the tail of a length trend in the bulk?
# outlier alleles = alleles beyond the rare gap (locked 22 Nov rule: largest gap between adjacent distinct lengths with <=1% of alleles beyond it, gap/bulk spread>=10 or L/p90>=10).
# bulk = the rest. bulk trend: Spearman rho of flank methylation (rm) vs length among bulk alleles. residual: outlier mean minus the bulk linear trend extrapolated to the outlier lengths.
import os,glob,pickle,numpy as np,pandas as pd,warnings
warnings.filterwarnings('ignore')
from scipy.stats import spearmanr
P=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/');O=P+'outputs/';R=O+'run_2026-12-01/'
bed=[l.rstrip().split(chr(9)) for l in open(P+'inputs/trgt_v2/adv12034.trgt.bed')]
def mlen(j): return len(bed[j][3].split('MOTIFS=')[1].split(';')[0].split(',')[0])
b=pd.read_csv(R+'locus_buckets_mix170h.csv').set_index('idx')
hits=set(b.index[b.outlier_hit.astype(str)=='True'])
rows=[]
for f in sorted(glob.glob(O+'cpg_all/mix170h_s*_alleles_INTERNAL.pkl')):
    d=pickle.load(open(f,'rb'))
    for j,dd in d.items():
        if j not in hits: continue
        L=np.asarray(dd['L'],float)/mlen(j);m=np.asarray(dd['rm'],float);k=np.isfinite(m)&(L>0);L=L[k];m=m[k]
        r=dict(idx=j,bucket=b.loc[j,'bucket'],shape=b.loc[j,'shape_cls'],n=len(L))
        if len(L)<200: rows.append(r);continue
        u=np.sort(np.unique(L));cnt=np.array([(L>x).sum() for x in u])/len(L)
        cand=[i for i in range(len(u)-1) if cnt[i]<=0.01 and cnt[i]>0]
        if not cand: rows.append(r);continue
        gaps=[(u[i+1]-u[i],i) for i in cand];g,i=max(gaps);thr=u[i]
        out=L>thr;bulk=~out
        if out.sum()<3 or bulk.sum()<100: rows.append(r);continue
        mo,mb,sb=m[out].mean(),m[bulk].mean(),m[bulk].std()
        rho,p=spearmanr(L[bulk],m[bulk]) if np.std(L[bulk])>0 else (np.nan,1.0)
        if np.std(L[bulk])>0:
            sl,ic=np.polyfit(L[bulk],m[bulk],1);pred=ic+sl*L[out].mean();res=mo-pred;se=m[bulk].std()/np.sqrt(out.sum())
        else: sl,pred,res,se=0,mb,mo-mb,m[bulk].std()/np.sqrt(out.sum())
        r.update(n_out=int(out.sum()),thr=thr,shift_sd=(mo-mb)/sb,rho_bulk=rho,p_bulk=p,slope_bulk=sl,res_z=res/se,same_sign=bool(np.sign(rho)==np.sign(mo-mb)))
        rows.append(r)
r=pd.DataFrame(rows)
def cls(x):
    if pd.isna(x.get('shift_sd')): return 'nofit'
    trend=(x.p_bulk<1e-3)&(abs(x.rho_bulk)>0.1)&x.same_sign
    beyond=abs(x.res_z)>=3
    if trend and not beyond: return 'tail of bulk trend'
    if trend and beyond: return 'trend plus extra step'
    if beyond: return 'step at outliers only'
    return 'weak both'
r['cls']=r.apply(cls,axis=1);r.to_csv(R+'outlier_specificity_INTERNAL.csv',index=False)
print(r.cls.value_counts().to_string());print(pd.crosstab(r.bucket,r.cls).to_string())
print(r.groupby('cls')[['n_out','shift_sd','rho_bulk']].median().round(2).to_string())
