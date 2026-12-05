# 191: supplementary figure, region-test sensitivity by methylation shape (simulation 190)
import os,glob,numpy as np,pandas as pd
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
P=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/outputs/')
d=pd.concat([pd.read_csv(f) for f in glob.glob(P+'cpg_all/sim190_s*_INTERNAL.csv')])
d['called']=d['called'].fillna(0).astype(float)
base=d[d.cond=='indep'][['idx','ncpg_flank']].drop_duplicates('idx')
base['ct']=pd.qcut(base.ncpg_flank,3,labels=['sparse CpGs','medium','dense CpGs'])
d=d.merge(base[['idx','ct']],on='idx')
def wil(k,n,z=1.96):
    p=k/n;c=(p+z*z/2/n)/(1+z*z/n);h=z*np.sqrt(p*(1-p)/n+z*z/4/n/n)/(1+z*z/n);return c-h,c+h
OI=dict(blue='#0072B2',orange='#E69F00',green='#009E73',verm='#D55E00',grey='#8C8C8C')
plt.rcParams.update({'font.size':7,'axes.labelsize':8,'axes.titlesize':8,'xtick.labelsize':7,'ytick.labelsize':7,'legend.fontsize':7,'pdf.fonttype':42,'svg.fonttype':'none'})
qs=[0.002,0.005,0.01,0.02,0.05,0.1,0.2,0.4]
fig,ax=plt.subplots(1,2,figsize=(7.2,3.0))
a=ax[0]
for e,c,l in ((1.0,OI['blue'],'step-off, full entry'),(0.5,OI['orange'],'step-off, 50% entry')):
    y=[];lo=[];hi=[]
    for q in qs:
        s=d[(d['shape']=='step')&(d.entry==e)&(d.q==q)].called;k,n=s.sum(),len(s);l_,h_=wil(k,n);y.append(k/n);lo.append(l_);hi.append(h_)
    a.plot(qs,y,'-o',color=c,ms=3,lw=1.2,label=l);a.fill_between(qs,lo,hi,color=c,alpha=0.15,lw=0)
for dl,ls in ((0.1,':'),(0.2,'--'),(0.4,'-')):
    s=d[d.cond=='graded_d%.2f'%dl].called;a.axhline(s.mean(),color=OI['green'],ls=ls,lw=1,label='graded, shift %.1f'%dl)
fp=d[d.cond=='indep'].called;a.axhline(fp.mean(),color=OI['verm'],lw=1,label='independent (false calls %d of %d)'%(fp.sum(),len(fp)))
a.set_xscale('log');a.set_xlabel('fraction of haplotypes above the switch (shift 0.4)');a.set_ylabel('fraction of loci called');a.set_ylim(-0.02,1.0)
a.legend(frameon=False,loc='upper left',fontsize=6.5);a.set_title('Region test sensitivity by shape',loc='left')
b=ax[1]
for ct,c in zip(['sparse CpGs','medium','dense CpGs'],(OI['grey'],OI['orange'],OI['blue'])):
    y=[]
    for q in qs:
        s=d[(d['shape']=='step')&(d.entry==1.0)&(d.q==q)&(d.ct==ct)].called;y.append(s.mean())
    n=int((d[(d.cond=='indep')&(d.ct==ct)]).shape[0]);b.plot(qs,y,'-o',color=c,ms=3,lw=1.2,label='%s (n %d loci)'%(ct,n))
b.set_xscale('log');b.set_xlabel('fraction of haplotypes above the switch (full entry)');b.set_ylim(-0.02,1.0);b.legend(frameon=False,loc='upper left');b.set_title('By flank CpG density',loc='left')
for t,x in zip('AB',ax):x.text(-0.14,1.04,t,transform=x.transAxes,fontsize=10,fontweight='bold')
for x in ax:x.spines[['top','right']].set_visible(False)
fig.tight_layout();os.makedirs(P+'figs/supp',exist_ok=True)
fig.savefig(P+'figs/supp/supp_sim_region_power.png',dpi=300);fig.savefig(P+'figs/supp/supp_sim_region_power.pdf')
print(d.groupby(['ct']).idx.nunique().to_dict())
for ct in ['sparse CpGs','medium','dense CpGs']:
    print(ct,[round(d[(d['shape']=='step')&(d.entry==1.0)&(d.q==q)&(d.ct==ct)].called.mean(),2) for q in qs])
