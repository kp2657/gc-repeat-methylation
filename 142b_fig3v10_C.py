# 142b: Fig 3 v10 (extended calls) panel C -- density volcano (Fig 1 F/K hexbin style). Run: python 139b_fig3v10_C.py
import os,sys,glob
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/')
sys.path.insert(0,HERE); from config import IN,OUT
from figlib import *
import numpy as np, pandas as pd
from matplotlib.colors import LogNorm
C=OUT; CA=C+'cpg_all/'; FIG=C+'figs/'
LD='#A65E00'; TEST='#F3D58E'
en=pd.read_csv(CA+'enrich141_all_INTERNAL.csv')
ef=pd.concat([pd.read_csv(f) for f in sorted(glob.glob(CA+'effect141_s*_INTERNAL.csv'))]).drop_duplicates('idx')
d=en.merge(ef,on='idx',how='left'); d['hit']=d.bh<0.05
print(d[['pobs','pperm','lfc','psf','q']].describe().round(4).to_string())
d['nlp']=-np.log10(d.pperm.clip(lower=1e-300)); fl=d.pperm.min(); print('floor p',fl,'n at floor',int((d.pperm<=fl*1.0001).sum()))
fig,ax=plt.subplots(figsize=(3.4,3.0)); fig.subplots_adjust(left=0.17,right=0.80,bottom=0.17,top=0.93)
ok=d.lfc.notna()
hb=ax.hexbin(d.lfc[ok],d.nlp[ok],gridsize=45,bins='log',cmap='Greys',mincnt=1,linewidths=0)
ax.scatter(d.lfc[ok&d.hit],d.nlp[ok&d.hit],s=5,color=LD,lw=0,label='BH < 0.05 (n=%d)'%int(d.hit.sum()))
thr=-np.log10(d.pperm[d.hit].max()); ax.axhline(thr,color='0.3',lw=0.6,ls='--')
ax.set_xlabel('Enrichment of called alleles in longest tail (log2)'); ax.set_ylabel('-log10 P (permutation)'); ax.legend(frameon=False,fontsize=7,loc='lower right')
nfl=int((d.pperm<=fl*1.0001).sum()); ax.text(0.97,0.17,'%d loci at permutation floor (P=%.0e)'%(nfl,fl),transform=ax.transAxes,fontsize=6.5,va='top',ha='right')
cb=fig.colorbar(hb,ax=ax,fraction=0.07,pad=0.03); cb.set_label('loci',fontsize=7); cb.ax.tick_params(labelsize=7)
ax.text(-0.2,1.04,'C',transform=ax.transAxes,fontsize=10,fontweight='bold')
fig.subplots_adjust(top=0.93)
PAL.save(fig,FIG+'fig3v10_C.png',dpi=300); print('saved')
