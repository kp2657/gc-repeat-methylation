# 124: CpG-loss check for methylation-first outlier haplotypes. CpG calls per read (fc/n) in the flank window, outlier haplotype vs locus median.
import os
_src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'120_meth_outliers.py')).read().split(chr(10))[:15]
exec(chr(10).join(_src))
C2=HERE+'outputs/'
Hh=pd.read_csv(C2+'cpg_all/meth_outlier_haps_INTERNAL.csv')
print('hap values',sorted(Hh.hap.unique())[:4],'cols',list(Hh.columns),flush=True)
pi={p:i for i,p in enumerate(pers)}
hv=sorted(Hh.hap.unique()); hmap={hv[0]:0,hv[1]:1} if len(hv)>1 else {hv[0]:0}
Hh['pi']=Hh.person.astype(str).map(pi); Hh=Hh[Hh.pi.notna()].copy(); Hh['pi']=Hh.pi.astype(int); Hh['h']=Hh.hap.map(hmap)
rows=[]; null=[]
for j,g in Hh.groupby('idx'):
    a1=np.where((n1[:,j]>=MINR)&(fc1[:,j]>=MINC),fc1[:,j]/np.maximum(n1[:,j],1),np.nan)
    a2=np.where((n2[:,j]>=MINR)&(fc2[:,j]>=MINC),fc2[:,j]/np.maximum(n2[:,j],1),np.nan)
    allv=np.concatenate([a1,a2]); allv=allv[np.isfinite(allv)]
    if len(allv)<50: continue
    med=np.median(allv)
    for _,r in g.iterrows():
        v=(a1 if r.h==0 else a2)[r.pi]
        if np.isfinite(v): rows.append((j,r.delta,med-v))
    nn=np.random.RandomState(j).choice(allv,min(40,len(allv)),replace=False); null.extend((med-nn).tolist())
R=pd.DataFrame(rows,columns=['idx','delta','deficit']); N=np.array(null)
R.to_csv(C2+'cpg_all/meth_outlier_cpg_deficit_INTERNAL.csv',index=False)
print('n outlier haps',len(R),'null',len(N))
for lab,m in [('hypo',R.delta<0),('hyper',R.delta>0)]:
    x=R.deficit[m]
    print(lab,len(x),'mean deficit',round(x.mean(),3),'frac>=0.75',round((x>=0.75).mean(),3),'frac>=1.5',round((x>=1.5).mean(),3),'locus-clustered loci',x.index.size)
print('null mean',round(N.mean(),3),'frac>=0.75',round((N>=0.75).mean(),3),'frac>=1.5',round((N>=1.5).mean(),3))
print('done',flush=True)
