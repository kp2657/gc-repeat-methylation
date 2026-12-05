
import os,sys,pickle,numpy as np,pandas as pd
from scipy.optimize import least_squares
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/')
exec(open(HERE+'53_stepgraded_lib.py').read())
m=pd.read_csv(B+'allele_anc_meta_cr2.csv')
rep=m[(m.q0<0.05)&(m.eff_m.abs()>=0.025)&m.agree]
print('loci',len(rep),flush=True)
def logi(p,x): return p[0]+(p[1]-p[0])/(1+np.exp(-(x-p[2])/p[3]))
store={}; rows=[]
for _,r in rep.iterrows():
    j=int(r.idx); ln,mf,cc=alleles(j); k=~np.isnan(ln)&~np.isnan(mf); ln,mf,cc=ln[k],mf[k],np.maximum(cc[k],1)
    lv=np.round(ln).astype(int); df=pd.DataFrame({'l':lv,'m':mf*cc,'c':cc,'n':1}).groupby('l').sum(); df=df[df.n>=3]
    if len(df)<6: continue
    x=df.index.values.astype(float); y=(df.m/df.c).values; w=df.c.values.astype(float); w=w/w.mean(); n=df.n.values
    store[j]=dict(x=x,y=y,w=w,n=n)
    R=x.max()-x.min(); sw=np.sqrt(w)
    A=np.vstack([np.ones_like(x),x]).T; coef=np.linalg.lstsq(A*sw[:,None],y*sw,rcond=None)[0]; rl=(w*(y-A@coef)**2).sum()
    tot=(w*(y-(w*y).sum()/w.sum())**2).sum()
    best=None
    for q in (0.15,0.3,0.5,0.7,0.85):
        for sc in (0.03,0.1,0.3):
            p0=[y[:2].mean(),y[-2:].mean(),x.min()+q*R,sc*R]
            lb=[0,0,x.min(),R/200]; ub=[1,1,x.max(),2*R]
            try: f=least_squares(lambda p:(y-logi(p,x))*sw,p0,bounds=(lb,ub),loss='soft_l1',f_scale=0.02)
            except Exception: continue
            rs=(w*(y-logi(f.x,x))**2).sum()
            if best is None or rs<best[0]: best=(rs,f.x)
    if best is None: continue
    rs,p=best; g=np.linspace(x.min(),x.max(),400); c=logi(p,g); d=np.gradient(c,g)
    dm=c[-1]-c[0]
    rows.append(dict(idx=j,n_len=len(x),R=R,r2_lin=1-rl/tot,r2_sig=1-rs/tot,x0_rel=(p[2]-x.min())/R,width_rel=4.4*p[3]/R,dmax=np.abs(d).max(),dm=dm,conc=np.abs(d).max()*R/max(abs(dm),1e-9),lo=p[0],hi=p[1],eff_m=r.eff_m))
    store[j]['p']=p
    print(len(rows),j,flush=True)
pd.DataFrame(rows).to_csv(B+'rep_sigmoid_v1.csv',index=False); pickle.dump(store,open(B+'rep_sigmoid_means.pkl','wb'))
print('done',len(rows),flush=True)
