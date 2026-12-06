
import os,sys,pickle,numpy as np,pandas as pd
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/'); sys.path.insert(0,HERE); B=HERE+'outputs/fig1/'
from figlib import *
import matplotlib.pyplot as plt
d=pd.read_csv(B+'rep_eqw_v1.csv'); S=pickle.load(open(B+'rep_eqw_means.pkl','rb'))
d['fit_ok']=(d.r2u>=0.5)&(d.snru>=3); mid=d[(d.conc>=3)&(d.conc<5)]
print('mid',len(mid),'ok',int(mid.fit_ok.sum()))
def logi(p,x): return p[0]+(p[1]-p[0])/(1+np.exp(-(x-p[2])/p[3]))
parts=[mid[mid.fit_ok].sample(min(8,int(mid.fit_ok.sum())),random_state=2),mid[~mid.fit_ok].sample(min(8,int((~mid.fit_ok).sum())),random_state=2)]
fig,ax=plt.subplots(4,4,figsize=(7.4,7.2))
for pi,g in enumerate(parts):
    for k in range(8):
        a=ax[pi*2+k//4,k%4]
        if k>=len(g): a.axis('off'); continue
        q=g.iloc[k]; s=S[int(q.idx)]; x,y,n,p=s['x'],s['y'],s['n'],s['p']
        a.scatter(x,y,s=4+14*np.sqrt(n/n.max()),color='#0072B2',lw=0,alpha=0.85)
        gx=np.linspace(x.min(),x.max(),400); a.plot(gx,logi(p,gx),color='k',lw=1)
        a.set_title('idx %d  conc %.1f  R2 %.2f  snr %.0f'%(int(q.idx),q.conc,q.r2u,q.snru),fontsize=6.5); a.tick_params(labelsize=7)
        if k%4==0: a.set_ylabel(['Well fit','Well fit','Poor fit','Poor fit'][pi*2+k//4],fontsize=7)
for a in ax[-1]: a.set_xlabel('Repeat units',fontsize=7)
fig.text(0.5,0.005,'Intermediate loci (concentration 3 to 5), equal weight per length. Well fit: R2 >= 0.5 and signal-to-noise >= 3.',ha='center',fontsize=6.5)
fig.tight_layout(rect=(0,0.02,1,1)); PAL.save(fig,HERE+'outputs/figs/figS_intermediate_examples',dpi=300); print('saved')
