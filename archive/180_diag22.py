
import os,sys,numpy as np,pandas as pd
from scipy.stats import rankdata,norm
P=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");O=P+"outputs/";R=O+"run_2026-12-01/"
src=open(P+"170g_region_mixed_observed.py").read().split("def one(j):")[0]
ids=[int(x) for x in open(R+"uncalled22.txt").read().split(",")]
os.environ["LOCI"]="583";os.environ["SHARD"]="0";os.environ["NSH"]="1";os.environ["OUTN"]="diag"
exec(src,globals())
cfd=pd.concat([pd.read_csv(O+"cpg_all/crossfit_nonhits_INTERNAL.csv"),pd.read_csv(O+"cpg_all/crossfit_hits_INTERNAL.csv")]).drop_duplicates("idx").set_index("idx")
def runs(t,th):
    fin=np.where(np.isfinite(t))[0];tt=t[fin]
    if len(tt)==0: return 0,0
    q=bh(2*norm.sf(np.abs(tt)));sig=q<th;best=0;i=0
    while i<len(tt):
        if not sig[i]: i+=1;continue
        j=i
        while j+1<len(tt) and sig[j+1] and np.sign(tt[j+1])==np.sign(tt[i]): j+=1
        best=max(best,j-i+1);i=j+1
    return len(fin),best
rows=[]
for j in ids:
    ix,X,Y=b.build_XY(j);uh,up,f,hg,isal=matrix(j);pos={int(p):i for i,p in enumerate(ix)};Pn=(uh//2).astype(int);Hn=(uh%2).astype(int)
    kp=np.array([int(p) in pos for p in Pn])&(hg>=0);L=np.array([X[pos[int(p)],h] for p,h in zip(Pn[kp],Hn[kp])],float);Lr=rankdata(L)/len(L)
    rl=int(bed[j][2])-int(bed[j][1]);cs_=(up>=-1000)&(up<=rl+1000)&((up<0)|(up>rl));ff=f[kp][:,cs_]
    t,beta,tw,tb,Nw=mixed(ff,Lr,hg[kp],Pn[kp]);N=np.isfinite(ff).sum(0)
    nfin,run05=runs(t,0.05);_,run20=runs(t,0.2)
    twc=np.where(np.isfinite(tw),tw,np.nan);_,runw=runs(twc,0.05)
    # random half
    HALF_=HALF[Pn[kp]];rs=[]
    for hh in (True,False):
        trn=HALF_==hh;th_=mixed(ff[trn],Lr[trn],hg[kp][trn],Pn[kp][trn])[0];rs.append(runs(th_,0.05)[1])
    rows.append(dict(idx=j,flank_cpg=int(cs_.sum()),fin_cpg_N30=nfin,med_N=int(np.median(N)),run_full_q05=run05,run_full_q20=run20,run_within_only=runw,run_halfA=rs[0],run_halfB=rs[1],agree=None))
t=pd.DataFrame(rows);ag=pd.read_csv(R+"hap_assignment_agreement_INTERNAL.csv").set_index("idx")["agree"];t["agree"]=ag.reindex(t.idx).values
t.to_csv(R+"diag22_INTERNAL.csv",index=False);print(t.round(2).to_string())
