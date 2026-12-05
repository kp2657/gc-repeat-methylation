
import os,pickle,numpy as np,pandas as pd
from scipy.optimize import least_squares
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/'); B=HERE+'outputs/fig1/'
S=pickle.load(open(B+'rep_sigmoid_means.pkl','rb')); eff=pd.read_csv(B+'rep_sigmoid_v1.csv').set_index('idx').eff_m
def logi(p,x): return p[0]+(p[1]-p[0])/(1+np.exp(-(x-p[2])/p[3]))
MS=3; rows=[]; S2={}
for j,s in S.items():
    x,y,w,n=s['x'],s['y'],s['w'],s['n']; N=len(x); R=x.max()-x.min(); sw=np.sqrt(w)
    gap=np.median(np.diff(x))
    A=np.vstack([np.ones_like(x),x]).T; co=np.linalg.lstsq(A*sw[:,None],y*sw,rcond=None)[0]; rl=(w*(y-A@co)**2).sum()
    tot=(w*(y-(w*y).sum()/w.sum())**2).sum()
    if N<2*MS+2: rows.append(dict(idx=j,ok=False,n_len=N)); continue
    xl=x[MS-1]+0.5*gap; xh=x[N-MS]-0.5*gap     # inflection must have >=MS lengths each side
    best=None
    for q in np.linspace(0.1,0.9,7):
        for sc in (0.03,0.1,0.3):
            x0=xl+q*(xh-xl); p0=[y[:MS].mean(),y[-MS:].mean(),x0,max(sc*R,R/200)]
            lb=[0,0,xl,R/200]; ub=[1,1,xh,2*R]
            try: f=least_squares(lambda p:(y-logi(p,x))*sw,p0,bounds=(lb,ub),loss='soft_l1',f_scale=0.02)
            except Exception: continue
            rs=(w*(y-logi(f.x,x))**2).sum()
            if best is None or rs<best[0]: best=(rs,f.x)
    if best is None: rows.append(dict(idx=j,ok=False,n_len=N)); continue
    rs,p=best; g=np.linspace(x.min(),x.max(),400); c=logi(p,g); d=np.gradient(c,g); dm=c[-1]-c[0]
    rows.append(dict(idx=j,ok=True,n_len=N,R=R,r2_lin=1-rl/tot,r2_sig=1-rs/tot,x0_rel=(p[2]-x.min())/R,width_rel=4.4*p[3]/R,conc=np.abs(d).max()*R/max(abs(dm),1e-9),nL=int(n[x<p[2]].sum()),nR=int(n[x>=p[2]].sum()),dm=dm,eff_m=eff.get(j,np.nan)))
    S2[j]=dict(x=x,y=y,w=w,n=n,p=p)
pd.DataFrame(rows).to_csv(B+'rep_sigmoid_v3.csv',index=False); pickle.dump(S2,open(B+'rep_sigmoid_means_v3.pkl','wb'))
d=pd.DataFrame(rows); f=d[d.ok]
print('fit',len(f),'of',len(d))
print('conc q',f.conc.quantile([.1,.25,.5,.75,.9]).round(2).tolist())
print('hist log2 conc',np.histogram(np.log2(f.conc.clip(1,64)),bins=[0,0.5,1,1.5,2,2.5,3,4,6.01])[0].tolist())
print('width_rel q',f.width_rel.quantile([.1,.25,.5,.75,.9]).round(2).tolist())
print('gain r2 med',round((f.r2_sig-f.r2_lin).median(),3),' r2_sig med',round(f.r2_sig.median(),2))
