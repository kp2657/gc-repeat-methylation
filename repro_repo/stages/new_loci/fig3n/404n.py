"""404: de novo window + dynamic quantile caller, all calibrated by permuting lengths within ancestry (whole procedure redone). Per-CpG score = rank-normal-ish z of rare-long haplotypes vs common-length haplotypes (percentile in common distribution). Window = best contiguous run (>=3 CpGs, gaps<=200bp) of summed z. Then 403 caller (quantile grid 0.90/.95/.99/.999, empirical exceedance, exact binomial, min p). Stat=-log10(min p)."""
import sys,os,glob,warnings,time;warnings.filterwarnings("ignore")
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");os.chdir(HERE);sys.argv=["x","0","16"]
src=open('/home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pilot/scripts/fig3n/378n.py').read();src=src[:src.index("from scipy.stats import rankdata as _rd")];exec(src)
from scipy.stats import binom
CA="outputs/cpg_all/"
J=pd.read_csv(CA+"jadhav_route_M_check_INTERNAL.csv");J=J[J.idx.notna()].copy();J["idx"]=J.idx.astype(int)
conf=["AFF3","PCMTD2","C11orf80","DIP2B","FAM193B","FRA10AC1","LINGO3","DPYSL4"]
QS=(0.90,0.95,0.99,0.999);CM=20;GAP=200;MINW=3;NPERM=100
def sets(hl):
    u,c=np.unique(hl,return_counts=True);cl=u[c>=CM];isC=np.isin(hl,cl)
    if isC.sum()<200:return None
    return isC,(~isC)&(hl>cl.max())
def zscores(f,isC,isR):
    fc=np.sort(f[isC],axis=0);nv=np.isfinite(f[isC]).sum(0);fr=f[isR];z=np.zeros(f.shape[1])
    for c in range(f.shape[1]):
        n=nv[c];col=fr[:,c];col=col[np.isfinite(col)]
        if n<50 or len(col)<3:continue
        lo=np.searchsorted(fc[:n,c],col,"left");hi=np.searchsorted(fc[:n,c],col,"right")
        z[c]=((lo+hi)/(2*n)).mean()-0.5;z[c]/=np.sqrt(1/12/len(col))
    return z
def best_window(z,up):
    br=np.where(np.diff(up)>GAP)[0]+1;st=np.r_[0,br];en=np.r_[br,len(z)];best=(0,None)
    for a,b in zip(st,en):
        m=b-a
        if m<MINW:continue
        cs=np.r_[0,np.cumsum(z[a:b])];cm=np.minimum.accumulate(cs[:m-MINW+1]);vals=cs[MINW:m+1]-cm
        j=int(np.argmax(vals))+MINW
        if vals[j-MINW]>best[0]:
            i=int(np.argmin(cs[:j-MINW+1]));best=(float(vals[j-MINW]),(a+i,a+j-1))
    return best
def caller(hm,isC,isR):
    ok=np.isfinite(hm);C=hm[isC&ok];R=hm[isR&ok];n=len(R)
    if n<3 or len(C)<200:return 0.0,None,0,0.0,1.0
    bp=(1.0,None,0,0.0)
    for q in QS:
        thr=np.quantile(C,q);p0=max(float((C>thr).mean()),1/len(C));k=int((R>thr).sum());p=float(binom.sf(k-1,n,p0))
        if p<bp[0]:bp=(p,q,k,n*p0)
    return min(1.0,bp[0]*len(QS)),bp[1],bp[2],bp[3],bp[0]
def run(f,up,hl):
    s=sets(hl)
    if s is None:return None
    isC,isR=s
    if isR.sum()<3:return None
    z=zscores(f,isC,isR);sc,w=best_window(z,up)
    if w is None:return dict(stat=0.0,w=None)
    hm=np.nanmean(f[:,w[0]:w[1]+1],axis=1);pc,q,k,e,praw=caller(hm,isC,isR)
    return dict(stat=-np.log10(max(praw,1e-300)),w=w,q=q,k=k,exp=e,nR=int(isR.sum()),pcall=pc)
rng=np.random.default_rng(14);rows=[];t0=time.time()
for _,r in J.iterrows():
    j=int(r.idx)
    try:
        up,hl,A,G,Ll,f=prep3(j);hl=np.asarray(hl,float);o=run(f,up,hl)
        if o is None:print(j,r.gene,"skip",flush=True);continue
        grp=[np.where(np.asarray(A)==a)[0] for a in np.unique(np.asarray(A))]
        null=[]
        for _bi in range(NPERM):
            hp=hl.copy()
            for g in grp:hp[g]=rng.permutation(hl[g])
            oo=run(f,up,hp);null.append(oo["stat"] if oo else 0.0)
        null=np.array(null);pp=(1+np.sum(null>=o["stat"]))/(1+NPERM)
        ps=[(1+np.sum(np.delete(null,i)>=null[i]))/NPERM for i in range(20)]
        row=dict(idx=j,gene=r.gene,conf=int(r.gene in conf),pperm=round(pp,4),stat=round(o["stat"],2),ncpg=(o["w"][1]-o["w"][0]+1) if o["w"] else 0,wlo=float(up[o["w"][0]]) if o["w"] else None,whi=float(up[o["w"][1]]) if o["w"] else None,q=o.get("q"),k=o.get("k"),exp=round(o.get("exp",0),2),nR=o.get("nR"),pseudo_lt05=round(float(np.mean(np.array(ps)<0.05)),2),sec=int(time.time()-t0))
        rows.append(row);print(row,flush=True);pd.DataFrame(rows).to_csv(CA+"proto404_INTERNAL.csv",index=False)
    except Exception as e:print(j,r.gene,"ERR",repr(e)[:150],flush=True)
print("done",flush=True)
