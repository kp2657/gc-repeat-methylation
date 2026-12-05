# 154 (from 149): volcano with x = change in methylation (locus median shift of called alleles vs reference). 149: Fig 3 panel C: density (Fig 1K style: mako_r smoothed density, shaded hit region, dashed threshold, bold label) + scatter volcano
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

cs=pd.read_csv(CA+'run141_137k_all_calls_INTERNAL.csv',usecols=['idx','shift']).groupby('idx')['shift'].median().rename('mshift')
d=d.merge(cs,on='idx',how='left'); d=d[d.mshift.notna()].copy(); print('with shift',len(d),'hits',int(d.hit.sum()),flush=True)
XR=[-1.0,1.0]
fig,ax=plt.subplots(figsize=(3.4,3.0)); fig.subplots_adjust(left=0.17,right=0.95,bottom=0.17,top=0.93)
nh_=d[~d.hit]; ax.scatter(nh_.mshift,nh_.nlp,s=3,color='#B3B3B3',lw=0,alpha=0.5,rasterized=True,label='Testable (n=%d)'%len(nh_))
hh=d[d.hit]; ax.scatter(hh.mshift,hh.nlp,s=7,color=BLUE,lw=0,label='Length-dependent (n=%d)'%int(d.hit.sum()))
ax.axhline(thr,color='#555555',lw=0.8,ls='--'); ax.axvline(0,color='#555555',lw=0.8,ls='--')
ax.set_xlim(*XR); ax.set_ylim(*YR); ax.set_xlabel('Change in methylation, called vs reference alleles',fontsize=8,labelpad=3)
ax.set_ylabel('-log10 P (permutation; analytic above 5)',fontsize=8,labelpad=3); ax.tick_params(labelsize=7)
ax.set_yticks([p for p,v in zip(TKP,TK) if p<=YR[1]]); ax.set_yticklabels([str(v) for p,v in zip(TKP,TK) if p<=YR[1]])
ax.legend(frameon=False,fontsize=7,loc='upper left',handletextpad=0.3,borderaxespad=0.2)
ax.text(-0.2,1.04,'D',transform=ax.transAxes,fontsize=10,fontweight='bold'); PAL.save(fig,FIG+'fig3v12_D_methvolcano',dpi=300); print('saved',flush=True)
