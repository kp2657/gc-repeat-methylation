# 196: how many called/shaped loci are really length-outlier switches (above-inflection alleles are Fig 1 length outliers)?
import os,glob,pickle,numpy as np,pandas as pd
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/');O=HERE+'outputs/'
os.environ['LOCI']='1802'
src=open(HERE+'170h_region_mixed_cfg.py').read();exec(src[:src.index('rows=[];store={}')],globals())
def mlen(j): return len(bed[j][3].split('MOTIFS=')[1].split(';')[0].split(',')[0])
b=pd.read_csv(O+'run_2026-12-01/locus_buckets_mix170h.csv')
st={}
for f in glob.glob(O+'cpg_all/mix170h_s*_alleles_INTERNAL.pkl'): st.update(pickle.load(open(f,'rb')))
def fig1_out(L):
    p90=np.percentile(L,90);out=L>=10*p90;med=np.median(L);u=np.unique(L[L>med])
    if len(u)>=2:
        sp=max(np.subtract(*np.percentile(L,[75,25])),1.0);g=np.diff(u);i=int(np.argmax(g))
        if g[i]>=10*sp: out|=L>u[i]
    return out
rows=[]
for _,r in b.iterrows():
    s=st.get(int(r.idx))
    if s is None or not np.isfinite(r.infl): continue
    L=np.asarray(s['L'],float);m=np.asarray(s['rm'],float);k=np.isfinite(m)&(L>0);L=L[k]
    u=np.round(L/mlen(int(r.idx)));o=fig1_out(L);above=u>r.infl
    if above.sum()<3: continue
    rows.append(dict(idx=int(r.idx),bucket=r.bucket,shape=r.shape_cls,above=int(above.sum()),fr_out=float((above&o).sum()/above.sum()),frac_above=float(above.mean())))
x=pd.DataFrame(rows);x['reclass']=x.fr_out>=0.8
print(len(x));print(x.groupby('bucket').reclass.agg(['sum','size']).to_string())
print('1802',x[x.idx==1802].to_dict('records'))
print('median frac above, reclass',round(float(x[x.reclass].frac_above.median()),4),'non',round(float(x[~x.reclass].frac_above.median()),4))
x.to_csv(O+'run_2026-12-01/reclass_outlier_by_length_INTERNAL.csv',index=False);print('DONE',flush=True)
