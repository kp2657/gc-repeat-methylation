# 149: Fig 3 panel C: density (Fig 1K style: mako_r smoothed density, shaded hit region, dashed threshold, bold label) + scatter volcano
import os,sys,glob
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/')
sys.path.insert(0,HERE); from config import IN,OUT
from figlib import *
import numpy as np, pandas as pd, seaborn as sns
from matplotlib.colors import LogNorm,to_rgb
from scipy.ndimage import gaussian_filter
C=OUT; CA=C+'cpg_all/'; FIG=C+'figs/'
en=pd.read_csv(CA+'enrich141_all_INTERNAL.csv')
ef=pd.concat([pd.read_csv(f) for f in sorted(glob.glob(CA+'effect141_s*_INTERNAL.csv'))]).drop_duplicates('idx')
d=en.merge(ef,on='idx',how='left'); d['hit']=d.bh<0.05; d=d[d.lfc.notna()].copy()
fl=d.pperm.min(); fm=(d.pperm<=fl*1.0001); nfl=int(fm.sum())
yy=np.where(fm,np.maximum(-np.log10(d.pobs.clip(lower=1e-300)),-np.log10(fl)),-np.log10(d.pperm)); d['nlp']=np.where(yy<=5,yy,5+2*np.log10(np.maximum(yy,5)/5)); thr=-np.log10(d.pperm[d.hit].max())
TK=[0,1,2,3,4,5,10,20,50,100,200]; TKP=[v if v<=5 else 5+2*np.log10(v/5) for v in TK]
nh=int(d.hit.sum()); print(len(d),nh,'thr',thr,'floor',fl,nfl,'lfc range',d.lfc.min(),d.lfc.max(),flush=True)
XR=[float(np.floor(d.lfc.min()*2)/2),float(np.ceil(d.lfc.max()*2)/2)]; YR=[0,float(np.ceil(d.nlp.max()*2)/2)+1.0]
cmap_=sns.color_palette('mako_r',as_cmap=True); cmap_.set_bad('white')
def base(ax):
    ax.set_xlabel('Enrichment of called alleles in longest tail (log2)',fontsize=8,labelpad=3); ax.set_ylabel('-log10 P (permutation; analytic above 5)',fontsize=8,labelpad=3); ax.set_yticks([p for p,v in zip(TKP,TK) if p<=YR[1]]); ax.set_yticklabels([str(v) for p,v in zip(TKP,TK) if p<=YR[1]]); ax.tick_params(labelsize=7)
    ax.set_xlim(*XR); ax.set_ylim(*YR)
# density
fig,ax=plt.subplots(figsize=(3.4,3.0)); fig.subplots_adjust(left=0.17,right=0.95,bottom=0.17,top=0.93)
H,_a,_b=np.histogram2d(d.lfc,d.nlp,bins=[60,60],range=[XR,YR]); Hs=gaussian_filter(H,1.0)
ax.imshow(np.ma.masked_less(Hs.T,0.3),origin='lower',extent=(XR[0],XR[1],YR[0],YR[1]),aspect='auto',cmap=cmap_,norm=LogNorm(vmin=0.3,vmax=Hs.max()),interpolation='bilinear')
gy=np.linspace(YR[0],YR[1],500); rg=np.zeros((500,500,4)); rg[...,:3]=to_rgb(BLUE); rg[...,3]=0.16*(gy[:,None]>=thr)*np.ones((1,500))
ax.imshow(rg,origin='lower',extent=(XR[0],XR[1],YR[0],YR[1]),aspect='auto',zorder=3,interpolation='nearest')
ax.axhline(thr,color='#555555',lw=0.8,ls='--',zorder=3); ax.axvline(0,color='#555555',lw=0.8,ls='--',zorder=3)
ax.text(0.03,0.97,'Length-dependent\n(BH<0.05, n=%d)'%nh,transform=ax.transAxes,ha='left',va='top',fontsize=8,color=BLUE,fontweight='bold',zorder=4)
ax.text(0.03,0.80,'%d loci beyond permutation\nresolution (analytic P)'%nfl,transform=ax.transAxes,ha='left',va='top',fontsize=7,color='#333333',zorder=4)
base(ax); ax.text(-0.2,1.04,'C',transform=ax.transAxes,fontsize=10,fontweight='bold'); PAL.save(fig,FIG+'fig3v11_C_density',dpi=300)
# volcano
fig,ax=plt.subplots(figsize=(3.4,3.0)); fig.subplots_adjust(left=0.17,right=0.95,bottom=0.17,top=0.93)
nh_=d[~d.hit]; ax.scatter(nh_.lfc,nh_.nlp,s=3,color='#B3B3B3',lw=0,alpha=0.5,rasterized=True,label='Testable (n=%d)'%len(nh_))
hh=d[d.hit]; ax.scatter(hh.lfc,hh.nlp,s=7,color=BLUE,lw=0,label='Length-dependent (n=%d)'%nh)
ax.axhline(thr,color='#555555',lw=0.8,ls='--'); ax.axvline(0,color='#555555',lw=0.8,ls='--'); base(ax)
ax.legend(frameon=False,fontsize=7,loc='upper left',handletextpad=0.3,borderaxespad=0.2); ax.text(-0.2,1.04,'C',transform=ax.transAxes,fontsize=10,fontweight='bold'); PAL.save(fig,FIG+'fig3v11_C_volcano',dpi=300)
print('saved',flush=True)
