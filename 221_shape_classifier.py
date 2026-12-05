
import pandas as pd,numpy as np,os,pickle
P=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/")
R=P+"outputs/run_2026-12-01/"
S={}
for c in range(4): S.update(pickle.load(open(R+"stash220_c%d_INTERNAL.pkl"%c,"rb")))
MINN=30;MAXB=8;JUMP=0.6;TOL=0.15;EXT=0.3;RNG=0.10
def profile(df):
    y=(df.m/df.c).values;n=df.n.values.astype(float);tot=n.sum();need=max(MINN,0.005*tot)
    bins=[];cn=0;cs=0
    for yy,nn in zip(y,n):
        cn+=nn;cs+=nn*yy
        if cn>=need: bins.append((cs/cn,cn));cn=0;cs=0
    if cn>0:
        if bins and cn<need: m,w=bins[-1];bins[-1]=((m*w+cs)/(w+cn),w+cn)
        else: bins.append((cs/cn,cn))
    return np.array([b[0] for b in bins]),np.array([b[1] for b in bins])
def classify(b):
    m=len(b)
    if m<2: return "too few supported groups"
    rng=b.max()-b.min()
    if rng<RNG: return "flat"
    if m==2: return "step-off"
    dd=np.diff(b);big=np.abs(dd).max()/rng
    mono_up=np.all(dd>=-TOL*rng);mono_dn=np.all(dd<=TOL*rng)
    if (mono_up or mono_dn):
        return "step-off" if big>=JUMP else "graded"
    imax,imin=b.argmax(),b.argmin();ends=(b[0],b[-1])
    if 0<imax<m-1 and b[imax]-max(ends)>=EXT*rng: return "hump"
    if 0<imin<m-1 and min(ends)-b[imin]>=EXT*rng: return "valley"
    return "irregular"
rows=[]
for j,df in S.items():
    b,w=profile(df)
    rows.append(dict(idx=int(j),shape221=classify(b),nbins=len(b),rng221=float(b.max()-b.min()) if len(b) else np.nan))
r=pd.DataFrame(rows)
t=pd.read_csv(R+"taxonomy_final218_INTERNAL.csv")
e=pd.read_csv(R+"eta217_allcalled_INTERNAL.csv")
m=t.merge(r,on="idx").merge(e,on="idx")
m.to_csv(R+"shape221_INTERNAL.csv",index=False)
print(len(m))
print(m.shape221.value_counts().to_string())
print(pd.crosstab(m.cls,m.shape221).to_string())
print(m.set_index("idx").loc[[8293,6024,1430,9220],["cls","shape221","nbins","rng221","eta2_all"]].round(2).to_string())
