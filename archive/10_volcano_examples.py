# 10: volcano, QQ and example loci for the paired graded methylation test (4,339 loci tested in 08).
import os,sys,time; HERE=os.path.dirname(os.path.abspath(__file__))+"/"; sys.path.insert(0,HERE); from config import IN,OUT
import numpy as np,pandas as pd,matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from figlib import *
from scipy import stats
GRY="#999999"; SKY="#56B4E9"; BLUE="#0072B2"; BLK="#000000"
H=os.path.expanduser("~"); A=H+"/cohort_v2/arrays/"; AR=H+"/cohort_v2/arrays_roi/"; HL=H+"/cohort_v2/arrays_hp_len/"; P=IN+"trgt_parsed/"; GAP=3; MINR=3; MINC=5
cal=pd.read_csv(OUT+"fig1/graded_calibrated.csv"); art=pd.read_csv(OUT+"fig1/artifact_checks.csv")[["idx","cpg_motif","eff_adj","z_adj","mean_dc","mean_dr"]]; cal=cal.merge(art,on="idx",how="left")
print("cols",list(cal.columns))
cal["p"]=2*stats.norm.sf(cal.z.abs()); cal["nl"]=-(np.log(2)+stats.norm.logsf(cal.z.abs()))/np.log(10); lam=float(np.median(cal.z**2)/0.4549)
hit=(cal.q<0.05)&(cal.eff.abs()>=0.02); sig=cal.q<0.05
print("loci",len(cal),"q<.05",int(sig.sum()),"hits",int(hit.sum()),"| among q<.05: |eff|<.005 %.3f, <.01 %.3f, >=.02 %.3f"%((cal.eff[sig].abs()<.005).mean(),(cal.eff[sig].abs()<.01).mean(),(cal.eff[sig].abs()>=.02).mean()))
print("median |eff| all %.4f, q<.05 %.4f; q<1e-6: n %d, share |eff|>=.02 %.3f; q<1e-10: n %d, share %.3f"%(cal.eff.abs().median(),cal.eff[sig].abs().median(),int((cal.q<1e-6).sum()),(cal.eff[cal.q<1e-6].abs()>=.02).mean(),int((cal.q<1e-10).sum()),(cal.eff[cal.q<1e-10].abs()>=.02).mean()))
print("lambda %.2f"%lam)
# example loci
top=cal[hit].reindex(cal[hit].z.abs().sort_values(ascending=False).index).head(4); tiny=cal[sig&(cal.eff.abs()<0.005)]; tiny=tiny.reindex(tiny.z.abs().sort_values(ascending=False).index).head(4)
ex=pd.concat([top.assign(kind="passes floor"),tiny.assign(kind="significant, tiny effect")])
pers=[l.strip() for l in open(H+"/trgt_parsed/persons.txt")]; spers=[l.strip() for l in open(A+"persons.txt")]; si={p:i for i,p in enumerate(spers)}; sel=np.array([si[p] for p in pers])
ld=lambda f: np.load(f,mmap_mode="r")[sel]
l1=ld(HL+"l1.npy"); l2=ld(HL+"l2.npy"); n1=ld(A+"n1.npy"); n2=ld(A+"n2.npy"); m1=ld(AR+"fm1.npy"); m2=ld(AR+"fm2.npy"); c1=ld(AR+"fc1.npy"); c2=ld(AR+"fc2.npy")
Lg=np.load(P+"long_len_loci_major.npy",mmap_mode="r"); Sh=np.load(P+"short_len_loci_major.npy",mmap_mode="r")
bed=[l.rstrip().split(chr(9)) for l in open(IN+"trgt_v2/adv12034.trgt.bed")]; mot=[b[3].split("MOTIFS=")[1].split(";")[0].split(",")[0] for b in bed]; mlen=np.array([len(m) for m in mot])
def pairs(j):
    L=np.asarray(Lg[j],float)/mlen[j]; S=np.asarray(Sh[j],float)/mlen[j]; a=np.asarray(l1[:,j],float); b=np.asarray(l2[:,j],float); r1=np.asarray(n1[:,j],float); r2=np.asarray(n2[:,j],float)
    cA=np.asarray(c1[:,j],float); cB=np.asarray(c2[:,j],float); mA=np.asarray(m1[:,j],float); mB=np.asarray(m2[:,j],float)
    ok=(r1>=MINR)&(r2>=MINR)&~np.isnan(a)&~np.isnan(b)&~np.isnan(L)&~np.isnan(S)&(cA>=MINC)&(cB>=MINC)&((L-S)>GAP); longA=a>=b
    fl=(np.where(longA,mA,mB)/np.where(longA,cA,cB))[ok]; fs=(np.where(longA,mB,mA)/np.where(longA,cB,cA))[ok]; return (L-S)[ok],fl-fs
fig=plt.figure(figsize=(9.6,7.6)); gs=fig.add_gridspec(3,4,height_ratios=[1.35,1,1],hspace=1.05,wspace=0.45,left=0.07,right=0.985,top=0.955,bottom=0.07)
ax=fig.add_subplot(gs[0,0:2]); ax.scatter(cal.eff[~hit],cal.nl[~hit],s=3,c=GRY,lw=0,alpha=0.6,rasterized=True); ax.scatter(cal.eff[hit],cal.nl[hit],s=5,c=BLUE,lw=0,rasterized=True)
for x in (-0.02,0.02): ax.axvline(x,color=BLK,lw=0.5,ls="--")
ax.axhline(-np.log10(0.05/len(cal)),color=BLK,lw=0.5,ls=":"); ax.set_xlabel("Adjusted mean methylation difference, longer minus shorter haplotype"); ax.set_ylabel("-log10 P (paired sign-flip z)"); ax.set_title("Volcano, %d loci tested; blue, q<0.05 and |effect|>=0.02 (n~%d)"%(len(cal),hit.sum()),loc="left",fontsize=8)
bx=fig.add_subplot(gs[0,2]); zs=np.sort(cal.z.values**2); ex_=stats.chi2.ppf((np.arange(1,len(zs)+1)-0.5)/len(zs),1); bx.scatter(ex_,zs,s=3,c=GRY,lw=0,rasterized=True); mx=max(ex_.max(),zs.max()); bx.plot([0,mx],[0,mx],color=BLK,lw=0.5); bx.set_xlabel("Expected z-squared"); bx.set_ylabel("Observed z-squared"); bx.set_title("QQ, lambda ~ %.1f"%lam,loc="left",fontsize=8); bx.set_xscale("symlog",linthresh=1); bx.set_yscale("symlog",linthresh=1)
cx=fig.add_subplot(gs[0,3]); cx.hist(cal.eff.clip(-0.1,0.1),bins=80,color=GRY,lw=0); cx.axvline(0,color=BLK,lw=0.5); cx.axvline(-0.02,color=BLK,lw=0.5,ls="--"); cx.axvline(0.02,color=BLK,lw=0.5,ls="--"); cx.set_xlabel("Adjusted mean difference"); cx.set_ylabel("Loci"); cx.set_title("Effect sizes",loc="left",fontsize=8)
for k,(_,r) in enumerate(ex.iterrows()):
    a_=fig.add_subplot(gs[1+k//4,k%4]); dl,dm=pairs(int(r.idx)); a_.scatter(dl,dm,s=3,c=GRY,lw=0,alpha=0.5,rasterized=True)
    if len(dl)>=40:
        qs=np.quantile(dl,np.linspace(0,1,6)); bi=np.clip(np.digitize(dl,qs[1:-1]),0,4); xm=[dl[bi==i].mean() for i in range(5)]; ym=[dm[bi==i].mean() for i in range(5)]; se=[dm[bi==i].std(ddof=1)/np.sqrt((bi==i).sum()) for i in range(5)]
        a_.errorbar(xm,ym,yerr=se,fmt="o-",color=BLUE,ms=3,lw=0.8,capsize=1.5)
    a_.axhline(0,color=BLK,lw=0.5,ls="--"); a_.set_ylim(np.quantile(dm,0.01)-0.02,np.quantile(dm,0.99)+0.02); b=bed[int(r.idx)]
    a_.set_title("%s:%s %s\n%s\nn~%d pairs, effect %+.3f, z~%.1f"%(b[0],b[1],mot[int(r.idx)][:8],r.kind,len(dl),r.eff,r.z),loc="left",fontsize=7)
    if k%4==0: a_.set_ylabel("Methylation difference")
    if k//4==1: a_.set_xlabel("Length difference (repeat units)")
fig.text(0.005,0.975,"A",fontsize=10,fontweight="bold"); fig.text(0.545,0.975,"B",fontsize=10,fontweight="bold"); fig.text(0.775,0.975,"C",fontsize=10,fontweight="bold"); fig.text(0.005,0.64,"D",fontsize=10,fontweight="bold")
os.makedirs(OUT+"figs",exist_ok=True); fig.savefig(OUT+"figs/figS_graded_volcano_examples.png",dpi=300); fig.savefig(OUT+"figs/figS_graded_volcano_examples.pdf")
ex[["idx","locus","kind","eff","z","q","cpg_motif"]].to_csv(OUT+"fig1/volcano_example_loci.csv",index=False); print(ex[["idx","kind","eff","z","q","cpg_motif"]].to_string(index=False)); print("done")