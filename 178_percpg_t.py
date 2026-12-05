
import os,sys,numpy as np,pandas as pd
from scipy.stats import rankdata
P=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");O=P+"outputs/";R=O+"run_2026-12-01/"
src=open(P+"170f_region_mixed_cov.py").read().split("def one(j):")[0]
os.environ["LOCI"]="583";os.environ["SHARD"]="0";os.environ["NSH"]="1";os.environ["OUTN"]="diag"
exec(src,globals())
cfd=pd.concat([pd.read_csv(O+"cpg_all/crossfit_nonhits_INTERNAL.csv"),pd.read_csv(O+"cpg_all/crossfit_hits_INTERNAL.csv")]).drop_duplicates("idx").set_index("idx")
for j in [1840,1802,1236]:
    ix,X,Y=b.build_XY(j);uh,up,f,hg,isal=matrix(j);pos={int(p):i for i,p in enumerate(ix)};Pn=(uh//2).astype(int);Hn=(uh%2).astype(int)
    kp=np.array([int(p) in pos for p in Pn])&(hg>=0);L=np.array([X[pos[int(p)],h] for p,h in zip(Pn[kp],Hn[kp])],float);Lr=rankdata(L)/len(L)
    ff=f[kp];t,beta,tw,tb,Nw=mixed(ff,Lr,hg[kp],Pn[kp]);N=np.isfinite(ff).sum(0)
    bs=int(bed[j][1]);cp=up.astype(np.int64)+bs;lo,hi=cfd.loc[j,"AB_start"],cfd.loc[j,"AB_end"];inr=(cp>=lo)&(cp<=hi)
    print(j,"haps",int(kp.sum()),"region CpGs",int(inr.sum()),"N haps per CpG (region) med",int(np.median(N[inr])),"| combined t",np.round(t[inr],1)[:8],"| tw",np.round(tw[inr],1)[:6],"| tb",np.round(tb[inr],1)[:6],"| n pairs",Nw[inr][:6],"| len unique",len(np.unique(np.round(L))),"top-length share",round(float(np.mean(np.round(L)==pd.Series(np.round(L)).mode()[0])),2))
