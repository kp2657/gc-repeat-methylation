
import os,sys,pickle,numpy as np,pandas as pd
from scipy.optimize import least_squares
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/'); sys.path.insert(0,HERE); B=HERE+'outputs/fig1/'
from figlib import *
import matplotlib.pyplot as plt
S0=pickle.load(open(B+'rep_sigmoid_means_v3.pkl','rb')); eff=pd.read_csv(B+'rep_sigmoid_v3.csv').set_index('idx').eff_m
def logi(p,x): return p[0]+(p[1]-p[0])/(1+np.exp(-(x-p[2])/p[3]))
MS=3; rows=[]; S={}
for j,s in S0.items():
    x,y,n=s['x'],s['y'],s['n']; N=len(x)
    if N<2*MS+2: continue
    R=x.max()-x.min(); gap=np.median(np.diff(x)); xl=x[MS-1]+0.5*gap; xh=x[N-MS]-0.5*gap
    A=np.vstack([np.ones_like(x),x]).T; co=np.linalg.lstsq(A,y,rcond=None)[0]; tot=((y-y.mean())**2).sum(); r2l=1-((y-A@co)**2).sum()/tot
    best=None
    for q in np.linspace(0.1,0.9,7):
        for sc in (0.03,0.1,0.3):
            p0=[y[:MS].mean(),y[-MS:].mean(),xl+q*(xh-xl),max(sc*R,R/200)]
            try: f=least_squares(lambda p:(y-logi(p,x)),p0,bounds=([0,0,xl,R/200],[1,1,xh,2*R]),loss='soft_l1',f_scale=0.02)
            except Exception: continue
            c=((y-logi(f.x,x))**2).sum()
            if best is None or c<best[0]: best=(c,f.x)
    if best is None: continue
    c,p=best; gx=np.linspace(x.min(),x.max(),400); cu=logi(p,gx); dd=np.gradient(cu,gx); dm=cu[-1]-cu[0]
    rows.append(dict(idx=j,n_len=N,conc=np.abs(dd).max()*R/max(abs(dm),1e-9),r2u=1-c/tot,r2lu=r2l,snru=abs(p[1]-p[0])/max(np.sqrt(c/N),1e-9),x0_rel=(p[2]-x.min())/R,eff_m=eff.get(j,np.nan)))
    S[j]=dict(x=x,y=y,n=n,p=p)
d=pd.DataFrame(rows); d.to_csv(B+'rep_eqw_v1.csv',index=False); pickle.dump(S,open(B+'rep_eqw_means.pkl','wb'))
t=d.set_index('idx')
good=[11007,4031,2058,2722,5341,4121,8407,10374,5977]; bad=[5651,3929,8285,11318,7135,1525,7560,1792,9885,8819]
print('GOOD'); print(t.reindex(good)[['conc','r2u','snru']].round(2).to_string()); print('BAD'); print(t.reindex(bad)[['conc','r2u','snru']].round(2).to_string())
d['fit_ok']=(d.r2u>=0.5)&(d.snru>=3); d['cls']=np.where(d.conc>=5,'step',np.where(d.conc<3,'graded','mid'))
print(pd.crosstab(d.cls,d.fit_ok).to_string())
groups=[('Step-off\nwell fit',d[(d.cls=='step')&d.fit_ok]),('Step-off\npoor fit',d[(d.cls=='step')&~d.fit_ok]),('Graded\nwell fit',d[(d.cls=='graded')&d.fit_ok]),('Graded\npoor fit',d[(d.cls=='graded')&~d.fit_ok])]
fig,ax=plt.subplots(4,4,figsize=(7.4,7.2))
for r,(lab,g) in enumerate(groups):
    for c in range(4):
        a=ax[r,c]
        if c>=len(g): a.axis('off'); continue
        q=g.sample(min(4,len(g)),random_state=5).iloc[c]; s=S[int(q.idx)]; x,y,n,p=s['x'],s['y'],s['n'],s['p']
        a.scatter(x,y,s=4+14*np.sqrt(n/n.max()),color='#0072B2',lw=0,alpha=0.85)
        gx=np.linspace(x.min(),x.max(),400); a.plot(gx,logi(p,gx),color='k',lw=1)
        a.set_title('idx %d  conc %.0f  R2 %.2f  snr %.0f'%(int(q.idx),q.conc,q.r2u,q.snru),fontsize=6.5); a.tick_params(labelsize=7)
        if c==0: a.set_ylabel(lab,fontsize=7)
for a in ax[-1]: a.set_xlabel('Repeat units',fontsize=7)
fig.text(0.5,0.005,'Equal weight per length. Well fit: R2 >= 0.5 and signal-to-noise >= 3. Step-off: conc >= 5. Graded: conc < 3.',ha='center',fontsize=6.5)
fig.tight_layout(rect=(0,0.02,1,1)); PAL.save(fig,HERE+'outputs/figs/figS_sigmoid_examples_v5',dpi=300); print('saved')
