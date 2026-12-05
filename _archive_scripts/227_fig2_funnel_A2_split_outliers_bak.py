
import pandas as pd,numpy as np,os,glob,pickle
import matplotlib;matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
H=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");D=H+"outputs/run_2026-12-01/"
m=pd.read_csv(D+"cmp226_INTERNAL.csv");t=pd.read_csv(D+"taxonomy_final218_INTERNAL.csv")
nd=pd.read_csv(D+"ndistinct_all_INTERNAL.csv")
m=m.drop(columns=["set_B"],errors="ignore").merge(t[["idx","LD"]],on="idx",how="left")
t=t.merge(nd[["idx","nd"]],on="idx");run=t[t.nd>=4].copy()
OUT=set(pd.read_csv(H+"outputs/fig1/outlier_calls_v4.csv").query("outlier").idx);N_all=len(run);N_out=int(run.idx.isin(OUT).sum());run=run[~run.idx.isin(OUT)].copy();R=set(run.idx);N=len(run);print("start all",N_all,"outliers removed",N_out,"start",N)
assessed=run[(run.nlen>=4)].idx;ass=set(assessed)
cl=m.set_index("idx").cls226
nass=ass-set(cl[cl=="too_few_lengths"].index)
base=m.LD.astype(bool)&(m.nlen>=4)&(m.n_len>=4)&m.idx.isin(R)
isld=base&(m.cls226.isin(["graded","step_off"])|((m.cls226=="unclassified")&(m.eta2_all>=0.25)))
ld=m[isld];G=int((ld.cls226=="graded").sum());S=int((ld.cls226=="step_off").sum());I=int((ld.cls226=="unclassified").sum())
A=len(nass);NA=N-A;LDn=len(ld);IND=A-LDn
print("run",N,"assessed",A,"not assessable",NA,"LD",LDn,"indep",IND,"graded",G,"step",S,"irregular",I)
pd.DataFrame({"idx":m[isld].idx,"cls":np.where(m[isld].cls226=="unclassified","irregular",m[isld].cls226)}).to_csv(D+"fig2_final_ld_INTERNAL.csv",index=False)
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":7,"axes.linewidth":0.6})
C=dict(grey="#B3B3B3",sky="#56B4E9",blue="#0072B2",green="#009E73",orange="#D55E00",irr="#999999")
fig=plt.figure(figsize=(7.2,7.4));ax=fig.add_axes([0.02,0.40,0.96,0.58]);ax.set_xlim(0,100);ax.set_ylim(0,62);ax.axis("off")
def box(x,y,w,h,txt,sub,col,tc="k"):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle="round,pad=0.2,rounding_size=1.2",fc=col,ec="none"))
    ax.text(x+w/2,y+h*0.64,txt,ha="center",va="center",fontsize=9,fontweight="bold",color=tc);ax.text(x+w/2,y+h*0.26,sub,ha="center",va="center",fontsize=6.5,color=tc)
def arr(x0,y0,x1,y1): ax.annotate("",xy=(x1,y1),xytext=(x0,y0),arrowprops=dict(arrowstyle="->",lw=0.8,color="#333"))
box(1,48,20,10,format(N_all,","),"variable repeats\n(>=4 distinct lengths)",C["blue"],"w")
box(25,48,20,10,format(N,","),"non-outlier\nvariable repeats",C["blue"],"w")
box(49,48,20,10,format(A,","),"assessable\n(>=4 usable lengths)",C["sky"])
box(73,48,25,10,format(IND,","),"independent of length",C["sky"])
box(1,31,20,9,format(N_out,","),"outlier repeats\n(see Fig. 3)",C["grey"])
box(25,31,20,9,format(NA,","),"not assessable\n(<4 usable lengths)",C["grey"])
box(73,31,25,9,format(LDn,","),"length-dependent",C["blue"],"w")
arr(21.4,53,24.6,53);arr(45.4,53,48.6,53);arr(69.4,53,72.6,53)
arr(11,47.6,11,40.6);arr(35,47.6,35,40.6);arr(69.4,50,85,40.6)
ax.text(22,41.5,"",fontsize=6)
box(42,10,16,9,format(G,","),"graded",C["green"],"w");box(60,10,16,9,format(S,","),"step-off",C["orange"],"w");box(78,10,16,9,format(I,","),"irregular",C["irr"],"w")
arr(83,30.6,50,19.6);arr(83,30.6,68,19.6);arr(83,30.6,86,19.6)
ax.text(2,25,"Length-dependent: person-cluster association (beta>=0.10) and either a\ngraded / step-off shape (R2>=0.5, SNR>=3, >=30 alleles per side) or eta2>=0.25.\nOutliers are handled in Fig. 3.",fontsize=6.3,va="top",color="#333")
fig.savefig(D+"fig2_funnel_part_INTERNAL.png",dpi=10)  # placeholder to keep fig alive
# examples
st={}
want=[]
okg=m[(m.cls226=="graded")&isld.reindex(m.index,fill_value=False)&(m.n_len>=8)].assign(sc=lambda d:d.r2u*d.snru).sort_values("sc",ascending=False)
gi=int(okg.idx.iloc[0]);ex=[("graded",gi),("step-off",1430),("step-off (short end)",9220),("irregular",6024)]
need={e[1] for e in ex}
for f in sorted(glob.glob(D+"stash220_c*_INTERNAL.pkl"))+[D+"stash216_INTERNAL.pkl"]:
    p=pickle.load(open(f,"rb"))
    for k in need:
        if k in p and k not in st: st[k]=p[k]
print("examples",ex,"found",list(st))
cols=[C["green"],C["orange"],C["orange"],C["irr"]]
for i,(lab,k) in enumerate(ex):
    a=fig.add_axes([0.07+i*0.235,0.07,0.19,0.22])
    if k in st:
        v=st[k];v=v[v.n>3];y=v.m/v.c*100
        a.plot(v.index,y,color=cols[i],lw=0.8);a.scatter(v.index,y,s=6+40*np.sqrt(v.n/v.n.max()),color=cols[i],lw=0)
    r=m[m.idx==k].iloc[0]
    a.set_title("%s\nlocus %d, eta2 %.2f"%(lab,k,r.eta2_all),fontsize=6.5);a.set_xlabel("length (repeat units)",fontsize=6.5)
    if i==0:a.set_ylabel("region methylation (%)",fontsize=6.5)
    a.tick_params(labelsize=6);[a.spines[s].set_visible(False) for s in ["top","right"]]
fig.text(0.02,0.33,"Examples (dot size ~ alleles per length)",fontsize=7,fontweight="bold")
fig.savefig(D+"../figs/draft/fig2_funnel_final_draft.png",dpi=200)
