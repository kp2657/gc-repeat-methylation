
import os,sys,numpy as np,pandas as pd
P=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");O=P+"outputs/"
HERE=os.path.dirname(os.path.abspath("__file__"))+"/"
src=open(P+"170f_region_mixed_cov.py").read().split("def one(j):")[0]
os.environ.setdefault("LOCI","583");os.environ.setdefault("SHARD","0");os.environ.setdefault("NSH","1");os.environ.setdefault("OUTN","diag")
exec(src,globals())
z=np.load(O+"cpg_all/paired_rows/phase.npz");loci=z["loci"];conc=z["conc"];lhap=z["lhap"]
cfd=pd.concat([pd.read_csv(O+"cpg_all/crossfit_nonhits_INTERNAL.csv"),pd.read_csv(O+"cpg_all/crossfit_hits_INTERNAL.csv")]).drop_duplicates("idx").set_index("idx")
for j in [583,416,651]:
    k=int(np.where(loci==j)[0][0]);ix,X,Y=b.build_XY(j);uh,up,f,hg,isal=matrix(j)
    pers=ix
    pset=set(np.where(conc[k])[0].tolist());print("locus",j,"paired persons",len(pset),"in build_XY ix",len(pset&set(int(p) for p in ix)),"matrix persons",len(set((uh//2).tolist())&pset))
    # assignment agreement
    pos={int(p):i for i,p in enumerate(ix)};agree=0;tot=0;ds=[]
    hp={int(h):i for i,h in enumerate(uh)}
    for p in pset:
        if p not in pos: continue
        lh=int(lhap[k,p]);xl=X[pos[p]]  # lengths hap1,hap2
        tot+=1;agree+=int((xl[lh-1]>xl[2-lh]) or False)
        a_=hp.get(p*2+lh-1);b_=hp.get(p*2+(2-lh))
        if a_ is not None and b_ is not None: ds.append(f[a_]-f[b_])
    ds=np.array(ds);print(" assignment: paired-long is longer in 170 X for",agree,"of",tot,"; n persons with both haps in matrix",len(ds))
    if len(ds):
        md=np.nanmean(ds,0);nn=np.isfinite(ds).sum(0);reg=(cfd.loc[j,"AB_start"],cfd.loc[j,"AB_end"])
        bed_s=int(bed[j][1]);cp=up+bed_s;inreg=(cp>=reg[0])&(cp<=reg[1])
        print(" paired region",reg,"CpGs in matrix within region",int(inreg.sum()),"; mean d in region",np.round(md[inreg],2)[:8],"n per CpG",nn[inreg][:8],"; AB_beta",round(float(cfd.loc[j,"AB_beta"]),3))
        print(" cpg coords relative: bed_s",bed_s,"matrix cpg count",len(up),"; median n persons per CpG overall",int(np.median(nn)))
