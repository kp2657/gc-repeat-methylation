
import sys,os;P=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");sys.path.insert(0,P);import fontguard
import numpy as np,pandas as pd
import matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from scipy.optimize import brentq
C=P+"outputs/cpg_all/";F=P+"outputs/figs/"
a=pd.read_csv(C+"fs417lv_pooled_2384_INTERNAL.csv");calls=pd.read_csv(C+"fs417lv_final43_calls_INTERNAL.csv")
f2=pd.read_csv(C+"fig2_final_set_lockedvar_INTERNAL.csv")
G="#009E73";GR="#999999"
plt.rcParams.update({"font.size":7,"axes.labelsize":8,"axes.spines.top":False,"axes.spines.right":False})
# A funnel
steps=[("Autosomal loci with outlier alleles (Fig 1)",4013),("Testable (common-length group and rare-long haplotypes present)",len(a)),("Permutation P <= 0.05",int((a.p<=0.05).sum())),("BH q < 0.05",int((a.q_bh<0.05).sum())),("SuSiE repeat PIP > 0.95 (gain calls)",len(calls))]
fig,ax=plt.subplots(figsize=(3.6,2.5));n0=steps[0][1]
for i,(l,v) in enumerate(steps):
    ax.barh(len(steps)-1-i,v,color=G if i==4 else "#B3B3B3",height=0.5)
    ax.text(v+n0*0.01,len(steps)-1-i,"%s"%format(v,","),va="center",fontsize=7)
    ax.text(0,len(steps)-1-i+0.33,l,fontsize=7,va="bottom")
ax.set_yticks([]);ax.set_xlim(0,n0*1.12);ax.set_xlabel("loci");ax.set_ylim(-0.5,len(steps)-0.1)
fig.tight_layout();fig.savefig(F+"fig3lv_A_old422_superseded.png",dpi=300);plt.close(fig)
# C volcano
isc=a.idx.isin(calls.idx).values
enr=np.log2((a.k.astype(float)+0.5)/(a.exp.astype(float)+0.5));st=np.log10(a.stat.astype(float).clip(lower=0.05)+1)
fig,ax=plt.subplots(figsize=(3.0,2.6))
ax.scatter(enr[~isc],st[~isc],s=3,c=GR,lw=0,alpha=.6)
ax.scatter(enr[isc],st[isc],s=7,c=G,lw=0)
ax.set_xlabel("flagged / expected rare-long haplotypes (log2)");ax.set_ylabel("log10(1 + statistic)")
ax.text(0.03,0.95,"%d gain calls (BH q<0.05, SuSiE PIP>0.95)"%isc.sum(),transform=ax.transAxes,va="top",color=G)
fig.tight_layout();fig.savefig(F+"fig3lv_C.png",dpi=300);plt.close(fig)
# D venn
A=set(f2.idx.astype(int));B=set(calls.idx.astype(int));ov=len(A&B);print("fig2",len(A),"fig3",len(B),"overlap",ov)
ra,rb=np.sqrt(len(A)/np.pi),np.sqrt(len(B)/np.pi)
def lens(d):
    if d>=ra+rb:return 0
    if d<=abs(ra-rb):return np.pi*min(ra,rb)**2
    a1=np.arccos((d*d+ra*ra-rb*rb)/(2*d*ra));b1=np.arccos((d*d+rb*rb-ra*ra)/(2*d*rb))
    return ra*ra*a1+rb*rb*b1-0.5*np.sqrt((-d+ra+rb)*(d+ra-rb)*(d-ra+rb)*(d+ra+rb))
d=brentq(lambda t:lens(t)-ov,abs(ra-rb)+1e-6,ra+rb-1e-6) if 0<ov<min(len(A),len(B)) else ra+rb
fig,ax=plt.subplots(figsize=(3.0,2.2))
ax.add_patch(Circle((0,0),ra,fc="#0072B2",alpha=.45,lw=0));ax.add_patch(Circle((d,0),rb,fc=G,alpha=.55,lw=0))
ax.text(-ra*0.5,0,"%d"%(len(A)-ov),ha="center",va="center");ax.text(d+rb*0.5,0,"%d"%(len(B)-ov),ha="center",va="center")
ax.annotate("%d shared"%ov,xy=((d-rb+ra)/2,0),xytext=((d-rb+ra)/2,-ra-1.5),ha="center",fontsize=7,arrowprops=dict(arrowstyle="-",lw=.5))
ax.text(0,ra+1,"Fig 2 independent",ha="center",color="#0072B2");ax.text(d,rb+1,"Fig 3 gain calls",ha="center",color=G)
ax.set_xlim(-ra-3,d+rb+3);ax.set_ylim(-ra-5,ra+9);ax.set_aspect("equal");ax.axis("off")
fig.tight_layout();fig.savefig(F+"fig3lv_D.png",dpi=300);plt.close(fig)
print("saved")
