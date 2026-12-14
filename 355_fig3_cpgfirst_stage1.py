"""355: Fig 3 stage-1 panels from CpG-first scan (frozen: PEN1.5 ZC1.5 GAP200 MINRUN3 KFRAC0.01, thr 4). CSV-only panels A funnel, B FDR, C gain/loss region size, D Jadhav 23 scores."""
import glob,os,numpy as np,pandas as pd,matplotlib
matplotlib.use("Agg");import matplotlib.pyplot as plt
H=os.path.dirname(os.path.abspath(__file__));CA=H+"/outputs/cpg_all/";FG=H+"/outputs/figs/"
plt.rcParams.update({"font.size":8,"axes.titlesize":8,"axes.labelsize":8,"xtick.labelsize":7,"ytick.labelsize":7,"legend.fontsize":7,"pdf.fonttype":42,"axes.spines.top":False,"axes.spines.right":False})
GAIN="#D55E00";LOSS="#0072B2";GR="#8C8C8C"
called=pd.read_csv(CA+"cpgfirst_called_final_INTERNAL.csv")
nul=pd.concat([pd.read_csv(f) for f in sorted(glob.glob(CA+"cpgfirst_null_s*_INTERNAL.csv"))]).drop_duplicates("idx")
obs=pd.concat([pd.read_csv(f) for f in sorted(glob.glob(CA+"cpgfirst_outl_[sx]*_INTERNAL.csv"))]).drop_duplicates("idx")
obs["sc"]=obs[["gain_s","loss_s"]].max(axis=1);obs=obs[obs.idx.isin(nul.idx)]
ns=nul[["g0","l0","g1","l1","g2","l2"]].max(axis=1)
nm=nul[["g0","l0","g1","l1","g2","l2"]].values
print("obs",len(obs),"null windows",len(nul),"called",len(called))
fig,ax=plt.subplots(1,4,figsize=(11,2.9),gridspec_kw={"width_ratios":[1.1,1,1,1.25]})
a=ax[0];lab=["Variable loci","Fig 1 outlier loci","With methylation","Scored (incl. chrX)","Called (flank shift)"];v=[11261,4105,2506,len(obs),len(called)]
a.barh(range(5)[::-1],v,color=[GR]*4+[GAIN]);a.set_yticks(range(5)[::-1]);a.set_yticklabels(lab)
for i,x in zip(range(5)[::-1],v):a.text(x,i,f" {x:,}",va="center",fontsize=7)
a.set_xscale("log");a.set_xlim(10,6e4);a.set_xlabel("loci");a.set_title("A  Funnel",loc="left")
a=ax[1];t=np.arange(1,12.01,0.25);fdr=[];no=[]
for th in t:
    o=(obs.sc>=th).sum();n=(nm>=th).sum()/3.0;no.append(o);fdr.append(n/o if o else np.nan)
a.plot(t,np.array(fdr)*100,color="k");a.axvline(4,color=GAIN,ls="--",lw=1);a.axhline(5,color=GR,ls=":",lw=1)
a.set_xlabel("score threshold");a.set_ylabel("empirical FDR (%)");a.set_title("B  Null-calibrated FDR",loc="left")
a2=a.twinx();a2.plot(t,no,color=LOSS,lw=1);a2.set_ylabel("observed loci",color=LOSS);a2.spines["right"].set_visible(True)
a=ax[2];g=called[called.dir=="gain"];l=called[called.dir=="loss"]
a.scatter(g.rn,g.m,s=14,color=GAIN,label="gain (%d)"%len(g));a.scatter(l.rn,l.m,s=14,color=LOSS,label="loss (%d)"%len(l))
a.set_xscale("log");a.set_yscale("log");a.set_xlabel("CpGs in region");a.set_ylabel("score");a.legend(frameon=False);a.set_title("C  Called regions",loc="left")
a=ax[3];J=[("AFF3",362),("LINGO3",88),("C11orf80",91),("XYLT1",42),("DIP2B",38),("PCMTD2",17),("FAM193B",13),("DPYSL4",12),("GIPC1",7.4),("ELF1",7.3),("CSNK1E",7.0),("FRA10AC1",5.5),("SETD6",4.7),("TMEM185A",3.8),("ABCD3",1.9),("FZD6",1.8),("TBC1D7",1.4),("ADARB1",0.3),("AFF2",0),("C9orf72",0),("CBL",0),("RALGAPA2",0),("FMR1",0)]
J=J[::-1];a.barh(range(len(J)),[max(s,0.1) for _,s in J],color=[GAIN if s>=4 else GR for _,s in J]);a.set_yticks(range(len(J)));a.set_yticklabels([n for n,_ in J],fontsize=6)
a.axvline(4,color="k",ls="--",lw=1);a.set_xscale("log");a.set_xlim(0.1,500);a.set_xlabel("CpG-first score (best window)");a.set_title("D  23 Jadhav loci: 13 called",loc="left")
plt.tight_layout();fig.savefig(FG+"fig3v16_stage1_ABCD.png",dpi=300);fig.savefig(FG+"fig3v16_stage1_ABCD.pdf")
