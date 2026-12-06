# 190: simulation of region-test sensitivity by methylation shape (real loci, real lengths/ancestry/noise; signal injected)
# Lengths are permuted across persons (NULLSEED, breaks any real length-methylation association); signal is added to a 10-CpG flank block as a function of permuted length rank.
import os,sys,pickle
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/')
os.environ['NULLSEED']=os.environ.get('NULLSEED','1')
src=open(HERE+'170h_region_mixed_cfg.py').read()
k=src.index('rows=[];store={}')
pre=src[:k]
old='Lr=rankdata(L)/len(L);'
assert old in pre
pre=pre.replace(old,'L,f=SIM(L,f);Lr=rankdata(L)/len(L);',1)
COND=None;CUR=0;TAILN=0;FEAS=True;TAILF=0.0
def SIM(L,f):
    global TAILN,FEAS,TAILF
    TAILN=0;FEAS=True;TAILF=0.0
    if COND is None or COND['shape']=='indep': return L,f
    n=len(L);r=(rankdata(L,method='average')-0.5)/n
    sh=COND['shape'];d=COND['delta'];q=COND['q'];e=COND['entry']
    if sh=='graded': S=r
    else:
        rng=np.random.RandomState(12345+int(CUR)*7+int(round(1000*q)))
        u=np.unique(L);cum=np.array([(L>=x).mean() for x in u])
        i=int(np.argmin(np.abs(np.log(cum/q))));FEAS=bool(q/2<=cum[i]<=q*2);TAILF=float(cum[i])
        S=(L>=u[i]).astype(float) if FEAS else np.zeros(n)
        if FEAS and e<1: S=S*(rng.rand(n)<e)
        TAILN=int((S>0).sum())
    nc=f.shape[1];w=min(10,nc);a=(nc-w)//2
    g=f.copy();g[:,a:a+w]=np.clip(g[:,a:a+w]+d*S[:,None],0,1)
    return L,g
from scipy.stats import rankdata
exec(pre,globals())
_bx=b.build_XY;_bc={}
def _bxc(j):
    if j not in _bc:_bc[j]=_bx(j)
    return _bc[j]
b.build_XY=_bxc
_mx=matrix;_mc={}
def matrix(j):
    if j not in _mc:_mc[j]=_mx(j)
    return _mc[j]
CONDS=[dict(name='indep',shape='indep',delta=0.0,q=0.0,entry=1.0)]
for d in (0.1,0.2,0.4): CONDS.append(dict(name='graded_d%.2f'%d,shape='graded',delta=d,q=1.0,entry=1.0))
for e in (1.0,0.5):
    for q in (0.002,0.005,0.01,0.02,0.05,0.1,0.2,0.4):
        CONDS.append(dict(name='step_e%.1f_q%.3f'%(e,q),shape='step',delta=0.4,q=q,entry=e))
rows=[]
for n_,j in enumerate(LOCI):
    CUR=j
    try:
        for cd in CONDS:
            COND=cd
            r,s=one(j)
            if r is not None:
                r.update(cond=cd['name'],shape=cd['shape'],delta=cd['delta'],q=cd['q'],entry=cd['entry'],tailn=TAILN,feas=FEAS,tailf=TAILF);rows.append(r)
    except Exception as ex: rows.append(dict(idx=j,err=repr(ex)[:120]))
    _bc.clear();_mc.clear()
    if n_%10==0: print(n_,len(LOCI),flush=True)
    pd.DataFrame(rows).to_csv(CA+OUTN+'_s%d_INTERNAL.csv'%SHD,index=False)
print('DONE',flush=True)
