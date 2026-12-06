# 201 all-data region test with person-level permutation null and selection inside the null (from 200): 194 with env knobs QTH, MINC, PCUT (variant sweep of the region caller thresholds)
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
PRE0 = '''
import os
TV = os.environ.get('TAILV','1')=='1'
def TAILF(Lbp):
    import numpy as _np
    L=_np.asarray(Lbp,float);p90=_np.percentile(L,90);t=_np.zeros(len(L),bool)
    if p90>0: t|=L>=10*p90
    med=_np.median(L);u=_np.unique(L[L>med])
    if len(u)>=2:
        iqr=max(_np.subtract(*_np.percentile(L,[75,25])),1.0);g=_np.diff(u);i=int(_np.argmax(g))
        if g[i]>=10*iqr:
            tt=L>u[i]
            if 3<=tt.sum()<=0.05*len(L): t|=tt
    return t if t.sum()>=3 else _np.zeros(len(L),bool)
'''
def _rep(txt,a,b):
    assert a in txt, a[:50]
    return txt.replace(a,b,1)
pre=_rep(pre,"Lr=rankdata(L)/len(L);","Lr=rankdata(L)/len(L);TAILX=TAILF(L).astype(float);")
pre=_rep(pre,"t=mixed(f[trn],Lr[trn],gk[trn],Pk[trn])[0];rg=call_region(t,sidx)","t=mixed(f[trn],Lr[trn],gk[trn],Pk[trn])[0];t_r=t;XT=Lr\n        if TV and TAILX[trn].sum()>=3:\n            t2=mixed(f[trn],TAILX[trn],gk[trn],Pk[trn])[0];t=np.where(np.isfinite(t2)&(~np.isfinite(t_r)|(np.abs(t2)>np.abs(t_r))),t2,t_r)\n        rg=call_region(t,sidx)")
pre=_rep(pre,"a,c=rg;regs.append((a,c,float(np.sign(t[a]))))","a,c=rg;regs.append((a,c,float(np.sign(t[a]))));XT=TAILX if (TV and TAILX[trn].sum()>=3 and np.nansum(np.abs(t2[a:c+1]))>np.nansum(np.abs(t_r[a:c+1]))) else Lr")
pre=_rep(pre,"res.append(mixed_cl(r_,Lr[tst],gk[tst],Pk[tst]))","_r=mixed_cl(r_,XT[tst],gk[tst],Pk[tst]);res.append((_r[0],_r[1],min(1.0,_r[2]*2)) if TV else _r)")
PRE1 = '''
BNULL = int(os.environ.get('BNULL','100'))
def PERMPREP(Pk,Hk):
    import numpy as _np
    ps,pi=_np.unique(Pk,return_inverse=True);h=_np.asarray(Hk).astype(int)
    T=-_np.ones((len(ps),2),int);T[pi,h]=_np.arange(len(pi));return pi,h,T,len(ps)
def PERMV(L,prep,rng):
    import numpy as _np
    pi,h,T,m=prep;sp=rng.permutation(m)[pi];idx=T[sp,h];alt=T[sp,1-h];idx=_np.where(idx>=0,idx,alt);idx=_np.where(idx>=0,idx,_np.arange(len(pi)))
    return _np.asarray(L,float)[idx]
'''
ALLD = '''rng_=np.random.default_rng(1000+j);prep_=PERMPREP(Pk,Hk)
    def stat_(Lr_,TX_):
        t1=mixed(f,Lr_,gk,Pk)[0];t=t1;t2=None
        if TV and TX_.sum()>=3:
            t2=mixed(f,TX_,gk,Pk)[0];t=np.where(np.isfinite(t2)&(~np.isfinite(t1)|(np.abs(t2)>np.abs(t1))),t2,t1)
        rg=call_region(t,sidx)
        if rg is None: return 0.0,None,t1,t2,t
        a_,c_=rg;return float(np.nansum(np.abs(t[a_:c_+1]))),rg,t1,t2,t
    S0,rg0,t1,t2,t=stat_(Lr,TAILX);cnt_=0;done_=0
    if S0>0:
        for b_ in range(BNULL):
            Lp=PERMV(L,prep_,rng_);Sb=stat_(rankdata(Lp)/len(Lp),TAILF(Lp).astype(float))[0];done_+=1
            if Sb>=S0: cnt_+=1
            if cnt_>=8: break
    p_=(1+cnt_)/(1+done_) if S0>0 else 1.0
    if rg0 is None:
        row.update(called=False,regA_n=0,regB_n=0,pperm=1.0,nperm=done_);return row,None
    a,c=rg0;sub=f[:,a:c+1][:,np.isfinite(t[a:c+1])];cn_=np.isfinite(sub).sum(1);r_=np.where(cn_>=np.ceil(0.5*sub.shape[1]),np.nanmean(np.where(np.isfinite(sub),sub,np.nan),1),np.nan)
    useT=(t2 is not None) and np.nansum(np.abs(t2[a:c+1]))>np.nansum(np.abs(t1[a:c+1]))
    be=mixed_cl(r_,TAILX if useT else Lr,gk,Pk)[0]
    called=bool(p_<float(os.environ.get('PCUT','0.05')) and abs(be)>=0.05)
    row.update(called=called,regA_n=c-a+1,regB_n=c-a+1,pperm=p_,beta_all=float(be),tailrun=bool(useT),nperm=done_);return row,None
    regs=[];rm=np.full(len(L),np.nan);res=[];EXT.clear()'''
pre=_rep(pre,"regs=[];rm=np.full(len(L),np.nan);res=[];EXT.clear()",ALLD)
pre=PRE1+pre

pre=PRE0+pre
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
