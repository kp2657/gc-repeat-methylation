
import os,sys,pickle,numpy as np,pandas as pd
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/'); sys.path.insert(0,HERE); B=HERE+'outputs/fig1/'
from figlib import *
import matplotlib.pyplot as plt
d=pd.read_csv(B+'rep_eqw_v1.csv'); S=pickle.load(open(B+'rep_eqw_means.pkl','rb'))
d['fit_ok']=(d.r2u>=0.5)&(d.snru>=3)
base=d.fit_ok&(d.conc>=4); print('current step-off',int(base.sum()))
for r2c,sn in ((0.3,2),(0.2,1.5),(0.1,1.0)):
    mv=(~d.fit_ok)&(d.conc>=15)&(d.r2u>=r2c)&(d.snru>=sn); print('conc>=15, R2>=',r2c,'snr>=',sn,'moves',int(mv.sum()))
mv=d[(~d.fit_ok)&(d.conc>=15)&(d.r2u>=0.2)&(d.snru>=1.5)].copy()
mv.to_csv(B+'rep_stepoff_rescue_candidates.csv',index=False)
print('conc>=15 total unclassified',int(((~d.fit_ok)&(d.conc>=15)).sum()))
def logi(p,x): return p[0]+(p[1]-p[0])/(1+np.exp(-(x-p[2])/p[3]))
g=mv.sample(min(16,len(mv)),random_state=4)
fig,ax=plt.subplots(4,4,figsize=(7.4,7.2))
for k,a in enumerate(ax.ravel()):
    if k>=len(g): a.axis('off'); continue
    q=g.iloc[k]; s=S[int(q.idx)]; x,y,n,p=s['x'],s['y'],s['n'],s['p']
    a.scatter(x,y,s=4+14*np.sqrt(n/n.max()),color='#0072B2',lw=0,alpha=0.85)
    gx=np.linspace(x.min(),x.max(),400); a.plot(gx,logi(p,gx),color='k',lw=1)
    a.set_title('idx %d  conc %.0f  R2 %.2f  snr %.1f'%(int(q.idx),q.conc,q.r2u,q.snru),fontsize=6.5); a.tick_params(labelsize=7)
for a in ax[-1]: a.set_xlabel('Repeat units',fontsize=7)
fig.text(0.5,0.005,'Loci that move to step-off: conc >= 15, fit below the main cut but R2 >= 0.2 and signal-to-noise >= 1.5.',ha='center',fontsize=6.5)
fig.tight_layout(rect=(0,0.02,1,1)); PAL.save(fig,HERE+'outputs/figs/figS_stepoff_rescue',dpi=300); print('saved',len(mv))
