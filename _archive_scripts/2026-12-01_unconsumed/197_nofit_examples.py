# 197: examples of loci with no fitted switch (infl NaN) in the bucket table: Fig 2 style, region mean per allele vs length (units)
import os,glob,pickle,numpy as np,pandas as pd
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/');O=HERE+'outputs/'
os.environ['LOCI']='1802'
src=open(HERE+'170h_region_mixed_cfg.py').read();exec(src[:src.index('rows=[];store={}')],globals())
def mlen(j): return len(bed[j][3].split('MOTIFS=')[1].split(';')[0].split(',')[0])
b=pd.read_csv(O+'run_2026-12-01/locus_buckets_mix170h.csv');b=b[b.infl.isna()].copy()
b['why']=np.where(b.n_len<6,'too few length levels (<6)',np.where(b.shape_cls.astype(str)=='unclassified','poor fit (R2<0.5 or SNR<3)','other'))
print(len(b));print(b.groupby(['bucket','why']).size().to_string(),flush=True)
st={}
for f in glob.glob(O+'cpg_all/mix170h_s*_alleles_INTERNAL.pkl'): st.update(pickle.load(open(f,'rb')))
b=b[b.idx.isin(list(st.keys()))]
rng=np.random.RandomState(5);ch=[]
for why,k in (('too few length levels (<6)',5),('poor fit (R2<0.5 or SNR<3)',5),('other',2)):
    q=b[(b.why==why)&(b.n_alleles>2000)]
    if len(q): ch+= [(int(i),why) for i in rng.choice(q.idx.values,min(k,len(q)),replace=False)]
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':7,'axes.labelsize':8,'axes.titlesize':6.5,'xtick.labelsize':7,'ytick.labelsize':7,'pdf.fonttype':42})
fig,axs=plt.subplots(3,4,figsize=(7.6,6.0));tab=[]
for ax,(j,why) in zip(axs.flat,ch):
    s=st[j];L=np.asarray(s['L'],float);m=np.asarray(s['rm'],float);k=np.isfinite(m)&(L>0);L=L[k];m=m[k]
    u=np.round(L/mlen(j)).astype(int);lv,cn=np.unique(u,return_counts=True)
    ax.scatter(u+np.random.RandomState(1).uniform(-.25,.25,len(u)),m,s=1.5,color='#8C8C8C',alpha=0.05,lw=0,rasterized=True)
    big=[(x,n) for x,n in zip(lv,cn) if n>=20]
    ax.errorbar([x for x,n in big],[m[u==x].mean() for x,n in big],yerr=[m[u==x].std() for x,n in big],fmt='o',color='#0072B2',ms=2.5,lw=0.7,capsize=0)
    r=b[b.idx==j].iloc[0]
    ax.set_title('idx %d | %s%s%s | n levels %d, alleles %d, %d with n>=20'%(j,str(r.bucket)[:18],chr(10),why,len(lv),len(u),len(big)),loc='left',fontsize=6)
    ax.set_ylim(-0.02,1.02);ax.spines[['top','right']].set_visible(False)
    tab.append(dict(idx=j,bucket=r.bucket,why=why,levels=len(lv),alleles=len(u),big_levels=len(big),maxfrac=float(cn.max()/cn.sum())))
for i,ax in enumerate(axs.flat):
    if i%4==0: ax.set_ylabel('region methylation')
    if i>=8: ax.set_xlabel('repeat length (units)')
fig.tight_layout();os.makedirs(O+'figs/supp',exist_ok=True)
fig.savefig(O+'figs/supp/supp_nofit_examples_INTERNAL.png',dpi=300)
print(pd.DataFrame(tab).round(3).to_string());print('DONE',flush=True)
