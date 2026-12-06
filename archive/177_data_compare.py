
import os,sys,numpy as np,pandas as pd
P=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");O=P+"outputs/";R=O+"run_2026-12-01/"
src=open(P+"170f_region_mixed_cov.py").read().split("def one(j):")[0]
os.environ["LOCI"]="583";os.environ["SHARD"]="0";os.environ["NSH"]="1";os.environ["OUTN"]="diag"
exec(src,globals())
z=np.load(O+"cpg_all/paired_rows/phase.npz");loci=z["loci"];conc=z["conc"];lhap=z["lhap"]
cfd=pd.concat([pd.read_csv(O+"cpg_all/crossfit_nonhits_INTERNAL.csv"),pd.read_csv(O+"cpg_all/crossfit_hits_INTERNAL.csv")]).drop_duplicates("idx").set_index("idx")
for j in [1840,1802,1236,416,651]:
    k=int(np.where(loci==j)[0][0]);uh,up,f,hg,isal=matrix(j);hp={int(h):i for i,h in enumerate(uh)}
    ps=[int(p) for p in np.where(conc[k])[0]];ds=[]
    for p in ps:
        a=hp.get(p*2+int(lhap[k,p])-1);c=hp.get(p*2+2-int(lhap[k,p]))
        if a is not None and c is not None: ds.append(f[a]-f[c])
    ds=np.array(ds);md=np.nanmean(ds,0);nn=np.isfinite(ds).sum(0)
    bs=int(bed[j][1]);cp=up.astype(np.int64)+bs
    out=[]
    for tag in ["AB","BA"]:
        lo,hi=cfd.loc[j,tag+"_start"],cfd.loc[j,tag+"_end"];inr=(cp>=lo)&(cp<=hi)
        out.append((tag,int(inr.sum()),round(float(np.nanmean(md[inr])),3) if inr.any() else None,int(np.median(nn[inr])) if inr.any() else 0,round(float(cfd.loc[j,tag+"_beta"]),3)))
    print(j,"paired persons",len(ps),"with both haps in matrix",len(ds),"| region (tag,nCpG in matrix,mean long-short diff from matrix,median n persons,paired AB/BA_beta):",out)
