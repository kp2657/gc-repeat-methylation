# 193: REAL example loci per shape/bucket (new calls), Fig 2 style: haplotype-level methylation vs allele length. INTERNAL (haplotype points).
import os,glob,pickle,numpy as np,pandas as pd
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/')
R=HERE+'outputs/run_2026-12-01/';C=HERE+'outputs/cpg_all/'
b=pd.read_csv(R+'locus_buckets_mix170h.csv')
m=pd.read_csv(C+'mix170h_merged_INTERNAL.csv')[['idx','nhap','ncpg_flank','nlen','called','betaA','betaB','regA_n','regB_n']]
b=b.merge(m,on='idx',how='left')
def pick(q,s,asc=False):
    q=q.sort_values(s,ascending=asc);return int(q.idx.iloc[0]) if len(q) else None
base=(b.nlen>=8)&(b.ncpg_flank>=40)
ch={}
ch['Step-off']=pick(b[base&(b.bucket=='step-off')],'snru')
ch['Graded']=pick(b[base&(b.bucket=='graded')],'snru')
ch['Mixed (step + outlier tail)']=pick(b[base&(b.bucket=='mixed')],'snru')
ch['Outlier only (not region-called)']=pick(b[base&(b.bucket=='outlier')&(b.region_called==False)&(b.outlier_hit==True)],'outlier_p',True)
ch['Outlier-like (region only)']=pick(b[base&(b.bucket=='outlier-like (region only)')],'nhap')
ind=m[(m.called==False)&(m.nlen>=20)&(m.ncpg_flank>=150)&(~m.idx.isin(b[b.outlier_hit==True].idx))]
ch['Independent of length (not called, well powered)']=int(ind.sort_values('nhap',ascending=False).idx.iloc[0]) if len(ind) else None
ch={k:v for k,v in ch.items() if v is not None};print(ch,flush=True)
os.environ['LOCI']=','.join(str(v) for v in ch.values())
src=open(HERE+'170h_region_mixed_cfg.py').read()
pre=src[:src.index('rows=[];store={}')]
old='Lr=rankdata(L)/len(L);'
assert old in pre
pre=pre.replace(old,'CAP(L,f,gk);Lr=rankdata(L)/len(L);',1)
CAPD={}
def CAP(L,f,g): CAPD.update(L=np.array(L,float),f=f.copy(),g=np.array(g))
exec(pre,globals())
store={}
for k,j in ch.items():
    CAPD.clear();r,s_=one(j)
    if not CAPD: print('no data',k,j);continue
    L=CAPD['L'];f=CAPD['f'];y=np.nanmean(np.where(np.isfinite(f),f,np.nan),axis=1);lab='flank mean'
    if s_ is not None and len(s_['rm'])>0:
        pass
    store[k]=dict(j=j,L=L,y=y,row=r)
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':7,'axes.labelsize':8,'axes.titlesize':7,'xtick.labelsize':7,'ytick.labelsize':7,'pdf.fonttype':42})
OI=['#0072B2','#009E73','#CC79A7','#D55E00','#E69F00','#8C8C8C']
fig,axs=plt.subplots(2,3,figsize=(7.4,4.6));rng=np.random.RandomState(1);tab=[]
for ax,(k,v),c in zip(axs.flat,store.items(),OI):
    L=v['L'];y=v['y'];ok=np.isfinite(L)&np.isfinite(y);L=L[ok];y=y[ok];r=v['row'] or {}
    lv=np.round(L).astype(int);u,cn=np.unique(lv,return_counts=True)
    xj=np.log10(np.maximum(L,1))+rng.uniform(-0.004,0.004,len(L))
    ax.scatter(xj,y,s=2,color=c,alpha=0.06,lw=0,rasterized=True)
    big=[(x,n) for x,n in zip(u,cn) if n>=20]
    xs=[np.log10(max(x,1)) for x,n in big];ms=[y[lv==x].mean() for x,n in big];sd=[y[lv==x].std() for x,n in big]
    ax.errorbar(xs,ms,yerr=sd,fmt='o',color=c,ms=3,lw=0.8,capsize=0)
    rare=(~np.isin(lv,[x for x,n in big])).sum()
    called=bool(r.get('called'))
    ax.set_title('%s%slocus %d: %s'%(k,chr(10),v['j'],'region CALLED' if called else 'region not called'),fontsize=6.5,loc='left',color=(OI[1] if called else OI[3]))
    ax.set_ylim(-0.02,1.02);ax.spines[['top','right']].set_visible(False)
    tab.append(dict(shape=k,idx=v['j'],n=len(L),levels=len(u),rare_haps=int(rare),called=called,betaA=r.get('betaA'),betaB=r.get('betaB')))
for i,ax in enumerate(axs.flat):
    if i%3==0: ax.set_ylabel('flank methylation (per haplotype)')
    if i>=3: ax.set_xlabel('log10 allele length')
fig.tight_layout();os.makedirs(HERE+'outputs/figs/supp',exist_ok=True)
fig.savefig(HERE+'outputs/figs/supp/supp_real_examples_INTERNAL.png',dpi=300);fig.savefig(HERE+'outputs/figs/supp/supp_real_examples_INTERNAL.pdf')
print(pd.DataFrame(tab).to_string());print('DONE',flush=True)
