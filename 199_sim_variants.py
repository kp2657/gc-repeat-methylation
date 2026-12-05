# 199: 194 with env knobs QTH, MINC, PCUT (variant sweep of the region caller thresholds)
# 194: realistic 4-class simulation (step-off, graded, outlier, independent) calibrated on Fig 2 / Fig 3 examples; tests the 170h region caller.
import os,sys
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/')
os.environ['NULLSEED']=os.environ.get('NULLSEED','1')
src=open(HERE+'170h_region_mixed_cfg.py').read()
pre=src[:src.index('rows=[];store={}')]
old='Lr=rankdata(L)/len(L);'
assert old in pre
old2="np.nanmax([row['pA'],row['pB']])<0.05"
assert old2 in pre
pre=pre.replace(old2,"np.nanmax([row['pA'],row['pB']])<float(os.environ.get('PCUT','0.05'))")
pre=pre.replace(old,'L,f=SIM(L,f);Lr=rankdata(L)/len(L);',1)
COND=None;CUR=0;INFO={}
from scipy.stats import rankdata
def sig(x): return 1/(1+np.exp(-x))
def tailset(L):
    # Fig 1 gap rule on the locus's own lengths: beyond the largest empty gap above the median, gap >= 10x max(IQR,1); need >=3 haplotypes
    med=np.median(L);u=np.unique(L[L>med])
    if len(u)<2: return None
    iqr=max(np.subtract(*np.percentile(L,[75,25])),1.0);g=np.diff(u);i=int(np.argmax(g))
    if g[i]<10*iqr: return None
    t=L>u[i]
    return t if 3<=t.sum()<=0.05*len(L) else None
def SIM(L,f):
    INFO.clear();INFO.update(feas=True,tailn=0,tailf=0.0)
    if COND is None or COND['cls']=='indep': return L,f
    n=len(L);u=np.unique(L);nc=f.shape[1];cls=COND['cls'];d=COND['delta'];S=np.zeros(n)
    w=15 if cls=='outlier' else 10;w=min(w,nc);a=(nc-w)//2
    base=np.nanmean(f[:,a:a+w])
    if not np.isfinite(base) or base>0.7: INFO['feas']=False;return L,f
    if cls=='step':
        cum=np.array([(L>x).mean() for x in u]);ok=[k for k in range(3,len(u)-3) if 0.05<=cum[k]<=0.5]
        if not ok: INFO['feas']=False;return L,f
        k=min(ok,key=lambda k:abs(cum[k]-0.2));S=(L>u[k]).astype(float);INFO.update(tailf=float(cum[k]))
    elif cls=='graded':
        if len(u)<6: INFO['feas']=False;return L,f
        lv=np.searchsorted(u,L)/(len(u)-1.0);S=sig((lv-0.5)/0.15);S=(S-S.min())/max(S.max()-S.min(),1e-9)
    elif cls=='outlier':
        t=tailset(L)
        if t is None: INFO['feas']=False;return L,f
        rng=np.random.RandomState(777+int(CUR));S=(t&(rng.rand(n)<COND['entry'])).astype(float);INFO.update(tailf=float(t.mean()))
    INFO['tailn']=int((S>0.5).sum())
    g=f.copy();g[:,a:a+w]=np.clip(g[:,a:a+w]+d*S[:,None],0,1)
    return L,g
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
CONDS=[dict(name='indep',cls='indep',delta=0.0,entry=1.0)]
for d in (0.15,0.25,0.4): CONDS.append(dict(name='step_d%.2f'%d,cls='step',delta=d,entry=1.0))
for d in (0.15,0.25,0.4): CONDS.append(dict(name='graded_d%.2f'%d,cls='graded',delta=d,entry=1.0))
for d in (0.3,0.5):
    for e in (1.0,0.5): CONDS.append(dict(name='outlier_d%.1f_e%.1f'%(d,e),cls='outlier',delta=d,entry=e))
rows=[]
for n_,j in enumerate(LOCI):
    CUR=j
    try:
        for cd in CONDS:
            COND=cd;r,s=one(j)
            if r is not None:
                r.update(cond=cd['name'],cls=cd['cls'],delta=cd['delta'],entry=cd['entry'],feas=INFO.get('feas',True),tailn=INFO.get('tailn',0),tailf=INFO.get('tailf',0.0));rows.append(r)
    except Exception as ex: rows.append(dict(idx=j,err=repr(ex)[:120]))
    _bc.clear();_mc.clear()
    if n_%10==0: print(n_,len(LOCI),flush=True)
    pd.DataFrame(rows).to_csv(CA+OUTN+'_s%d_INTERNAL.csv'%SHD,index=False)
print('DONE',flush=True)
