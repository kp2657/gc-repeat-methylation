# 122: Fig 3 v4, descriptive. Methylation outliers called on their own (script 120); enrichment for Fig 1 length outliers is the last subpanel. Fig 1 untouched.
import os,sys
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/')+''
sys.path.insert(0,HERE); from config import IN,OUT,THRESH
import numpy as np, pandas as pd, matplotlib, matplotlib.ticker
from figlib import *
from matplotlib.gridspec import GridSpec
from matplotlib.patches import FancyBboxPatch,FancyArrowPatch
from statsmodels.stats.contingency_tables import StratifiedTable
C=OUT; FIG=OUT+'figs/'
CT='#F3D58E'; CH='#A65E00'; CD=BLUE
L=pd.read_csv(C+'cpg_all/meth_outlier_loci_INTERNAL.csv'); Hh=pd.read_csv(C+'cpg_all/meth_outlier_haps_INTERNAL.csv')
NP=11788; nout=(L.n_mup+L.n_mdn).values
up=Hh[Hh.delta>0]; dn=Hh[Hh.delta<0]
pp=Hh.groupby('person').size(); 
print('haps',len(Hh),'hyper',len(up),'hypo',len(dn),'loci>=1',int((nout>0).sum()),'>=5',int((nout>=5).sum()),'>=20',int((nout>=20).sum()),'persons with >=1',len(pp),'median per person (carriers)',float(pp.median()),'max',int(pp.max()),'p99',float(pp.quantile(0.99)))
fig=plt.figure(figsize=(11.5,5.0)); gs=GridSpec(2,4,figure=fig,width_ratios=[1.0,1.0,1.0,1.0],left=0.03,right=0.985,bottom=0.10,top=0.93,wspace=0.50,hspace=0.75)
# A funnel
axA=fig.add_subplot(gs[:,0]); axA.set_xlim(0,1); axA.set_ylim(0,1); axA.axis('off')
boxes=[(f"{len(L):,} loci",f"{NP:,} persons; {int(L.n_hap.sum())/1e6:.0f} M valid haplotype-locus units",CT),
 (f"{len(Hh):,} outlier haplotypes",f"methylation outliers: |z| >= 5, |shift| >= 0.20\nwithin ancestry; {len(up):,} hyper, {len(dn):,} hypo",CH),
 (f"{int((nout>0).sum()):,} loci with >= 1",f"{int((nout>=5).sum()):,} with >= 5; {int((nout>=20).sum()):,} with >= 20",CT),
 (f"{len(pp):,} persons with >= 1",f"median {pp.median():.0f} per carrier; 99th percentile {pp.quantile(0.99):.0f}",CT)]
hh=0.20; ys=[0.78,0.53,0.28,0.03]
for (a,b,c),y in zip(boxes,ys):
    axA.add_patch(FancyBboxPatch((0.03,y),0.94,hh,boxstyle='round,pad=0.01,rounding_size=0.02',fc=c,ec='none',alpha=0.9 if c==CT else 1.0))
    axA.text(0.5,y+hh*0.68,a,ha='center',va='center',fontsize=8,fontweight='bold',color='k' if c==CT else 'w')
    axA.text(0.5,y+hh*0.27,b,ha='center',va='center',fontsize=7,color='k' if c==CT else 'w')
for y0,y1 in zip(ys[:-1],ys[1:]): axA.add_patch(FancyArrowPatch((0.5,y0-0.005),(0.5,y1+hh+0.005),arrowstyle='-|>',mutation_scale=7,color='0.35',lw=0.8))
def fmt(ax,title,xl,yl):
    ax.set_title(title,fontsize=8,loc='left'); ax.set_xlabel(xl,fontsize=8); ax.set_ylabel(yl,fontsize=8); ax.tick_params(labelsize=8,length=2.5,width=0.5)
    for s in ['top','right']: ax.spines[s].set_visible(False)
# B shift distribution
axB=fig.add_subplot(gs[0,1]); bins=np.linspace(0.2,1.0,17)
axB.hist(up.delta.clip(upper=1.0),bins=bins,color=CH,histtype='step',lw=1.4,label='hyper'); axB.hist(-dn.delta.clip(lower=-1.0),bins=bins,color=CD,histtype='step',lw=1.4,label='hypo')
axB.set_yscale('log'); fmt(axB,'Size of the shift','|Shift| from ancestry median','Haplotypes'); axB.legend(fontsize=7,frameon=False)
# C per-locus
axC=fig.add_subplot(gs[0,2]); v=np.sort(nout[nout>0]); x=np.unique(v); y=[(v>=k).mean() for k in x]
axC.plot(x,y,color=CH,lw=1.2); axC.set_xscale('log'); axC.set_yscale('log'); fmt(axC,'Per locus','Outlier haplotypes per locus','Fraction of loci with >= x')
# D per person
axD=fig.add_subplot(gs[0,3]); v=np.sort(pp.values); x=np.unique(v); y=[(v>=k).mean() for k in x]
axD.plot(x,y,color=CH,lw=1.2); axD.set_xscale('log'); axD.set_yscale('log'); fmt(axD,'Per person','Outlier haplotypes per person','Fraction of carriers with >= x')
# E allele specificity
axE=fig.add_subplot(gs[1,1])
def cls(h):
    o=h.other_delta.values; d=h.delta.values; a=np.abs(o)
    return np.array([(a<0.10).sum(),((a>=0.10)&(a<0.20)).sum(),((a>=0.20)&(np.sign(o)==np.sign(d))).sum(),((a>=0.20)&(np.sign(o)!=np.sign(d))).sum()])
for i2,(h,c,nm) in enumerate([(up,CH,'hyper'),(dn,CD,'hypo')]):
    vals=cls(h)/len(h); axE.bar(np.arange(4)+(i2-0.5)*0.38,vals,width=0.36,color=c,label=nm)
axE.set_xticks(range(4)); axE.set_xticklabels(['< 0.10','0.10-0.20','>= 0.20\nsame','>= 0.20\nopposite'],fontsize=7); fmt(axE,'Other haplotype of the person','Shift of the other haplotype','Fraction of outlier haplotypes'); axE.legend(fontsize=7,frameon=False)
print('allele spec all',np.round(cls(Hh)/len(Hh),3))
# F ancestry
axF=fig.add_subplot(gs[1,2]); gr=['afr','amr','eas','eur','sas']; share=Hh.anc.value_counts(normalize=True).reindex(gr).fillna(0).values
pc=np.array([3017,2653,1458,2927,1229],float); pc=pc/pc.sum()
axF.bar(np.arange(5)-0.19,pc,width=0.36,color=GRY,label='All persons'); axF.bar(np.arange(5)+0.19,share,width=0.36,color=CH,label='Outlier haplotypes')
axF.set_xticks(range(5)); axF.set_xticklabels([g.upper() for g in gr],fontsize=7); fmt(axF,'Ancestry','','Share'); axF.set_ylim(0,0.40); axF.legend(fontsize=7,frameon=False,loc='upper center',ncol=2,columnspacing=0.8,handlelength=1.0)
print('ancestry share outliers',dict(zip(gr,np.round(share,3))),'persons',dict(zip(gr,np.round(pc,3))))
# G enrichment for length outliers
axG=fig.add_subplot(gs[1,3]); mh={}
for nm in ['any','up','dn']:
    ok=L[((L['a_'+nm]+L['b_'+nm])>0)&((L['a_'+nm]+L['c_'+nm])>0)&(L['d_'+nm]>0)]
    st=StratifiedTable([np.array([[r['a_'+nm],r['b_'+nm]],[r['c_'+nm],r['d_'+nm]]],float) for _,r in ok.iterrows()]); lo,hi=st.oddsratio_pooled_confint(); mh[nm]=(float(st.oddsratio_pooled),float(lo),float(hi))
for i,(lb,nm) in enumerate([('Any','any'),('Hyper','up'),('Hypo','dn')]):
    o,lo,hi=mh[nm]; y=2-i; col=CH if nm!='dn' else CD
    axG.plot([lo,hi],[y,y],color=col,lw=1.2); axG.plot([o],[y],'o',color=col,ms=4.5); axG.text(hi*1.04,y,f"{o:.1f}",va='center',fontsize=7)
axG.axvline(1,color='0.5',lw=0.6,ls='--'); axG.set_yticks([2,1,0]); axG.set_yticklabels(['Any','Hyper','Hypo'],fontsize=8); axG.set_xscale('log'); axG.xaxis.set_minor_locator(matplotlib.ticker.NullLocator()); axG.set_xlim(0.9,9); axG.set_xticks([1,2,4,8]); axG.set_xticklabels(['1','2','4','8'],fontsize=8)
fmt(axG,'Rich for length outliers','Odds ratio (Mantel-Haenszel)','')
print('MH',mh)
align_letters(fig,[[('A',axA)],[('B',axB),('E',axE)],[('C',axC),('F',axF)],[('D',axD),('G',axG)]])
PAL.save(fig,FIG+'fig3v4_methoutliers.png',dpi=300,bbox_inches='tight'); print('saved fig3v4')
