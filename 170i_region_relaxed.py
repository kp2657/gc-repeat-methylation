
# 170: region-first, allele-level length dependence (Fig 2 style) + shape features, one pass over the Fig 3 per-CpG haplotype matrices.
# Unit = haplotype (allele) with TRGT length assigned as in 136/153a (het: long to longer read-based haplotype, ties dropped). Flank CpGs only (outside repeat, within 1 kb), ancestry-group fixed effects.
# Region: cross-fit by random person halves (seed 7): per-CpG t of methylation on within-locus length rank (group-centred) in one half, BH q<0.05 same-sign run of >=MINC adjacent flank CpGs (one side of the repeat), best by sum|t|; tested in the other half on the person-clustered region mean. Swap halves.
import os,sys,warnings,collections,pickle
warnings.filterwarnings('ignore')
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/')
src=open(HERE+'153b_fig3v12_B.py').read()
cut=src.split('from matplotlib.colors import LinearSegmentedColormap')[0].replace('cov>=5','cov>=%s'%os.environ.get('MCOV','5'))
exec(cut,globals())
import numpy as np,pandas as pd
from scipy.stats import norm,rankdata
b.g=collections.defaultdict(lambda: pd.DataFrame({'person':[],'hap':[]}))
SHD=int(os.environ.get('SHARD','0'));NSHD=int(os.environ.get('NSH','1'));OUTN=os.environ.get('OUTN','reg170');MINC=int(os.environ.get('MINC','5'));COVF=float(os.environ.get('COVF','0.5'))
LOCI=[int(x) for x in os.environ['LOCI'].split(',')] if os.environ.get('LOCI') else pd.read_csv(CA+'../run_2026-12-01/loci_scanned.csv').idx.astype(int).tolist()
LOCI=sorted(LOCI)[SHD::NSHD]
HALF=np.random.RandomState(7).rand(len(m.pg))<0.5
def bh(p):
    o=np.argsort(p);r=np.empty(len(p));r[o]=np.arange(1,len(p)+1);q=p*len(p)/r
    qs=np.minimum.accumulate(q[o][::-1])[::-1];out=np.empty(len(p));out[o]=np.minimum(qs,1);return out
def cpg_t(f_,L_,g_):
    ok=np.isfinite(f_);Lc=np.zeros_like(f_);fc=np.zeros_like(f_)
    for gg in np.unique(g_):
        mk=g_==gg;okg=ok[mk];cnt=np.maximum(okg.sum(0),1)
        Lm=(np.where(okg,L_[mk][:,None],0.0)).sum(0)/cnt;fm=(np.where(okg,f_[mk],0.0)).sum(0)/cnt
        Lc[mk]=np.where(okg,L_[mk][:,None]-Lm,0.0);fc[mk]=np.where(okg,f_[mk]-fm,0.0)
    sxx=(Lc**2).sum(0);sxy=(Lc*fc).sum(0);syy=(fc**2).sum(0);N=ok.sum(0);beta=sxy/np.maximum(sxx,1e-12);rss=np.maximum(syy-beta*sxy,1e-12)
    df=np.maximum(N-len(np.unique(g_))-1,1);se=np.sqrt(rss/df/np.maximum(sxx,1e-12));t=beta/se;t[(N<30)|(sxx<1e-9)]=np.nan
    return t,beta
def clustered(y,L_,g_,cl):
    ok=np.isfinite(y);y=y[ok];L_=L_[ok];g_=g_[ok];cl=cl[ok]
    if len(y)<30 or len(np.unique(L_))<3: return np.nan,np.nan,np.nan
    Lc=np.zeros_like(y);yc=np.zeros_like(y)
    for gg in np.unique(g_):
        mk=g_==gg;Lc[mk]=L_[mk]-L_[mk].mean();yc[mk]=y[mk]-y[mk].mean()
    sxx=(Lc**2).sum()
    if sxx<1e-9: return np.nan,np.nan,np.nan
    be=(Lc*yc).sum()/sxx;e=yc-be*Lc;sc=pd.Series(Lc*e).groupby(cl).sum().values;se=np.sqrt((sc**2).sum())/sxx
    z=be/max(se,1e-12);return be,z,2*norm.sf(abs(z))
EXT=[];LAST=[np.nan]*3
NULLSEED=int(os.environ.get('NULLSEED','0'))
def mixed(f_,L_,g_,P_):
    n,m=f_.shape;codes,uniq=pd.factorize(P_);k=len(uniq);cnt=np.bincount(codes,minlength=k)
    Lp=np.bincount(codes,weights=L_,minlength=k)/cnt;gc=pd.factorize(g_)[0];gp=np.zeros(k,int);gp[codes]=gc
    ok=np.isfinite(f_);S=np.zeros((k,m));N=np.zeros((k,m));np.add.at(S,codes,np.where(ok,f_,0.0));np.add.at(N,codes,ok.astype(float))
    fp=np.where(N>0,S/np.maximum(N,1),np.nan);tb,bb=cpg_t(fp,Lp,gp)
    with np.errstate(all='ignore'):
        seb=np.where(np.isfinite(tb)&(tb!=0),np.abs(bb/tb),np.nan)
    order=np.argsort(codes,kind='stable');starts=np.cumsum(cnt)-cnt;two=np.where(cnt==2)[0]
    i1=order[starts[two]];i2=order[starts[two]+1];a=np.where(L_[i2]>=L_[i1],i2,i1);b_=np.where(L_[i2]>=L_[i1],i1,i2)
    dL=L_[a]-L_[b_];kp_=dL>0;a=a[kp_];b_=b_[kp_];dL=dL[kp_]
    if len(a)>0:
        df=f_[a]-f_[b_];okd=np.isfinite(df);dfz=np.where(okd,df,0.0);dl=np.where(okd,dL[:,None],0.0)
        sxx=(dl**2).sum(0);sxy=(dl*dfz).sum(0);Nw=okd.sum(0);bw=sxy/np.maximum(sxx,1e-12)
        rss=(((dfz-bw*dl)**2)*okd).sum(0);sew=np.sqrt(rss/np.maximum(Nw-1,1)/np.maximum(sxx,1e-12));sew[(Nw<15)|(sxx<1e-9)|(sew<=0)]=np.nan
    else:
        bw=np.full(m,np.nan);sew=np.full(m,np.nan);Nw=np.zeros(m,int)
    with np.errstate(all='ignore'):
        wi=np.where(np.isfinite(sew),1/sew**2,0.0);wb=np.where(np.isfinite(seb),1/seb**2,0.0)
        W=wi+wb;beta=(np.nan_to_num(bw)*wi+np.nan_to_num(bb)*wb)/np.where(W>0,W,np.nan);t=beta*np.sqrt(W)
        tw=bw/sew
    t=np.where(W>0,t,np.nan)
    if os.environ.get('STAT','comb')=='wp':
        use=np.isfinite(sew);t=np.where(use,bw/np.where(use,sew,1),t);beta=np.where(use,bw,beta)
    return t,beta,tw,tb,Nw
def mixed_cl(y,L_,g_,P_):
    ok=np.isfinite(y)
    if ok.sum()<30 or len(np.unique(L_[ok]))<3:
        LAST[:]=[np.nan]*3;return np.nan,np.nan,np.nan
    t,beta,tw,tb,Nw=mixed(y[ok][:,None],L_[ok],g_[ok],P_[ok]);LAST[:]=[float(tw[0]),float(tb[0]),float(Nw[0])]
    if not np.isfinite(t[0]): return np.nan,np.nan,np.nan
    return float(beta[0]),float(t[0]),float(2*norm.sf(abs(t[0])))
def call_region(t,sidx):
    p=2*norm.sf(np.abs(t));q=np.full(len(t),np.nan);fin=np.isfinite(t);q[fin]=bh(p[fin])
    sig=np.isfinite(q)&(q<0.05);best=None;bs=0;i=0;n=len(t)
    while i<n:
        if not sig[i]: i+=1;continue
        j2=i
        while j2+1<n and sig[j2+1] and np.sign(t[j2+1])==np.sign(t[i]): j2+=1
        if j2-i+1>=MINC:
            s_=np.abs(t[i:j2+1]).sum()
            if s_>bs: bs=s_;best=(i,j2)
        i=j2+1
    return best
def call_region(t,sidx):
    fin=np.where(np.isfinite(t))[0];n=len(fin)
    mn=MINC if n>=5 else 2
    if n<mn: return None
    tt=t[fin];sd=np.asarray(sidx)[fin]
    sig=bh(2*norm.sf(np.abs(tt)))<float(os.environ.get('QTH','0.05'));best=None;bs=0.0;i=0
    while i<n:
        if not sig[i]: i+=1;continue
        j2=i;ns=1
        while True:
            k=j2+1
            if k<n and sig[k] and np.sign(tt[k])==np.sign(tt[i]) and sd[k]==sd[i]: j2=k;ns+=1;continue
            if k+1<n and (not sig[k]) and sig[k+1] and np.sign(tt[k+1])==np.sign(tt[i]) and sd[k]==sd[i] and sd[k+1]==sd[i]: j2=k+1;ns+=1;continue
            break
        if ns>=mn:
            s_=np.abs(tt[i:j2+1][sig[i:j2+1]]).sum()
            if s_>bs: bs=s_;best=(int(fin[i]),int(fin[j2]))
        i=j2+1
    return best
def stepfeat(x,y):
    o=np.argsort(x,kind='mergesort');x=x[o];y=y[o];n=len(y);cs=np.cumsum(y);cs2=np.cumsum(y*y);tot=cs[-1];sst=cs2[-1]-tot**2/n
    xs=np.unique(x);best=(np.inf,None)
    idx=np.searchsorted(x,xs,side='right')
    for k in idx[:-1]:
        if k<10 or n-k<10: continue
        l=cs[k-1];sl=cs2[k-1];r=tot-l;sr=cs2[-1]-sl;sse=(sl-l*l/k)+(sr-r*r/(n-k))
        if sse<best[0]: best=(sse,k)
    if best[1] is None: return dict(step_r2=np.nan,cp_len=np.nan,frac_hi=np.nan,step_diff=np.nan)
    k=best[1];return dict(step_r2=1-best[0]/max(sst,1e-12),cp_len=float(x[k-1]),frac_hi=(n-k)/n,step_diff=float(y[k:].mean()-y[:k].mean()))
def one(j):
    ix,X,Y=b.build_XY(j)
    if NULLSEED: X=X[np.random.RandomState(NULLSEED*100003+j).permutation(len(X))]
    if len(ix)<100: return None,None
    uh,up,f,hg,isal=matrix(j)
    if len(up)<2: return None,None
    pos={int(p):i for i,p in enumerate(ix)};Pn=(uh//2).astype(int);Hn=(uh%2).astype(int)
    kp=np.array([int(p) in pos for p in Pn])&(hg>=0)
    if kp.sum()<100: return None,None
    rl=int(bed[j][2])-int(bed[j][1]);cs_=(up>=-1000)&(up<=rl+1000)&((up<0)|(up>rl))
    if cs_.sum()<2: return None,None
    f=f[kp][:,cs_];upf=up[cs_];sidx=(upf>rl).astype(int);Pk=Pn[kp];Hk=Hn[kp];gk=hg[kp]
    L=np.array([X[pos[int(p)],h] for p,h in zip(Pk,Hk)],float);Lr=rankdata(L)/len(L);hf=HALF[Pk]
    row=dict(idx=j,nhap=int(kp.sum()),ncpg_flank=int(cs_.sum()),nlen=int(len(np.unique(np.round(L)))))
    regs=[];rm=np.full(len(L),np.nan);res=[];EXT.clear()
    for hh in (True,False):
        trn=hf==hh;tst=~trn;t=mixed(f[trn],Lr[trn],gk[trn],Pk[trn])[0];rg=call_region(t,sidx)
        if rg is None: regs.append(None);res.append((np.nan,np.nan,np.nan));EXT.append((np.nan,np.nan,np.nan));continue
        a,c=rg;regs.append((a,c,float(np.sign(t[a]))))
        sub=f[tst][:,a:c+1][:,np.isfinite(t[a:c+1])];cnt=np.isfinite(sub).sum(1);r_=np.where(cnt>=np.ceil(COVF*sub.shape[1]),np.nanmean(np.where(np.isfinite(sub),sub,np.nan),1),np.nan);rm[tst]=r_
        res.append(mixed_cl(r_,Lr[tst],gk[tst],Pk[tst]));EXT.append(tuple(LAST))
    for k,(rg,r) in enumerate(zip(regs,res)):
        s='A' if k==0 else 'B';row['reg'+s+'_n']=(rg[1]-rg[0]+1) if rg else 0;row['reg'+s+'_lo']=int(upf[rg[0]]) if rg else np.nan;row['reg'+s+'_hi']=int(upf[rg[1]]) if rg else np.nan
        row['reg'+s+'_sign']=rg[2] if rg else np.nan;row['beta'+s]=r[0];row['z'+s]=r[1];row['p'+s]=r[2]
    for k_,e_ in enumerate(EXT):
        row[("zwA","zwB")[k_]]=e_[0];row[("zbA","zbB")[k_]]=e_[1];row[("npairA","npairB")[k_]]=e_[2]
    called=bool(regs[0] and regs[1] and regs[0][2]==regs[1][2] and np.nanmax([row['pA'],row['pB']])<0.05);row['called']=called
    if called:
        okm=np.isfinite(rm);y=rm[okm].copy();x=L[okm];gg=gk[okm]
        for g_ in np.unique(gg): y[gg==g_]-=y[gg==g_].mean()
        Lrk=Lr[okm];bl=np.polyfit(Lrk,y,1);sse_l=((y-np.polyval(bl,Lrk))**2).sum();sst=((y-y.mean())**2).sum()
        row.update(lin_slope_rank=float(bl[0]),lin_r2=1-sse_l/max(sst,1e-12));row.update(stepfeat(x,y))
        rkv=np.round(L[okm]);u,cn=np.unique(rkv,return_counts=True);row['top2_share']=float(np.sort(cn)[-2:].sum()/cn.sum())
        return row,dict(hap=uh[kp][okm],L=x,rm=rm[okm],grp=gk[okm])
    return row,None
rows=[];store={}
for n_,j in enumerate(LOCI):
    try:
        r,s=one(j)
        if r is not None: rows.append(r)
        if s is not None: store[j]=s
    except Exception as ex: rows.append(dict(idx=j,err=repr(ex)[:120]))
    if n_%50==0: print(n_,len(LOCI),flush=True)
pd.DataFrame(rows).to_csv(CA+OUTN+'_s%d_INTERNAL.csv'%SHD,index=False);pickle.dump(store,open(CA+OUTN+'_s%d_alleles_INTERNAL.pkl'%SHD,'wb'))
print('done',SHD,len(rows),len(store),flush=True)
