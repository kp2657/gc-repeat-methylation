
import sys,os;P=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");sys.path.insert(0,P);import fontguard
import numpy as np,pandas as pd
import matplotlib,matplotlib.ticker;matplotlib.use("Agg");import matplotlib.pyplot as plt
R=pd.read_csv(P+"outputs/cpg_all/fig3n_HKgain_features_INTERNAL.csv")
print(R.feature.tolist())
G="#009E73"
plt.rcParams.update({"font.size":7,"axes.labelsize":8,"axes.spines.top":False,"axes.spines.right":False})
R=R.iloc[::-1].reset_index(drop=True)
fig,ax=plt.subplots(figsize=(3.4,max(2.4,0.19*len(R)+0.8)))
y=np.arange(len(R))
for i,r in R.iterrows():
    sig=r.q<0.1
    ax.plot([r.lo,r.hi],[i,i],c=G if sig else "#999999",lw=1)
    ax.scatter([r.OR],[i],s=14,c=G if sig else "#999999",zorder=3)
ax.axvline(1,c="k",lw=.6,ls=":");ax.set_xscale("log");ax.set_xticks([0.25,0.5,1,2,4]);ax.set_xticklabels(["0.25","0.5","1","2","4"]);ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter());ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator());ax.set_yticks(y);ax.set_yticklabels(R.feature)
ax.set_xlabel("odds ratio, gain calls (%d) vs other outlier loci (%d)"%(int(R.n_group.iloc[0]),int(R.n_other.iloc[0])))
ax.text(0.98,1.0,"green: BH q<0.1",transform=ax.transAxes,ha="right",va="bottom",color=G)
fig.tight_layout();fig.savefig(P+"outputs/figs/fig3n_E.png",dpi=300);plt.close(fig);print("saved")
