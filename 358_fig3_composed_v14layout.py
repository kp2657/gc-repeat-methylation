"""358: Fig 3 in the v14_composed layout, CpG-first set (54 loci). A funnel + 4 example loci; C score vs effect; D region size vs |effect|; G Venn (Fig1/Fig2/Fig3); E genomic features; F motif. Writes outputs/figs/fig3v18_composed.png/.pdf"""
import os,glob,numpy as np,pandas as pd
os.chdir(os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline"))
src=open("312_fig3_examples.py").read();src=src[:src.index("from matplotlib.colors")];exec(src)
import matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch,Circle
CA="outputs/cpg_all/";FG="outputs/figs/"
plt.rcParams.update({"font.size":7,"axes.titlesize":7,"axes.labelsize":7,"xtick.labelsize":6,"ytick.labelsize":6,"legend.fontsize":6,"pdf.fonttype":42,"axes.spines.top":False,"axes.spines.right":False})
GN="#009E73";LS="#CC79A7";BL="#0072B2";OR="#E69F00";GY="#B3B3B3"
called=pd.read_csv(CA+"cpgfirst_called_final_INTERNAL.csv")
eff=pd.concat([pd.read_csv(f) for f in glob.glob(CA+"effect_s*_INTERNAL.csv")]).drop_duplicates("idx")
sc=pd.concat([pd.read_csv(f,usecols=["idx","gain_s","loss_s"]) for f in glob.glob(CA+"cpgfirst_outl_[sx]*_INTERNAL.csv")]).drop_duplicates("idx");sc["score"]=sc[["gain_s","loss_s"]].max(axis=1)
eff=eff.merge(sc[["idx","score"]],on="idx",how="left").merge(called[["idx","m","rn"]],on="idx",how="left")
eff["score"]=np.where(eff.called==1,eff.m,eff.score);eff["rn"]=eff.rn
eff["sd"]=np.where(eff.dir=="gain",eff.delta,-eff.delta)
FS=pd.read_csv(CA+"fig3_EF_split_cpgfirst_INTERNAL.csv");FA=pd.read_csv(CA+"fig3_AEF_features_INTERNAL.csv")
fig=plt.figure(figsize=(7.5,10.0));
top=fig.add_gridspec(1,6,left=0.04,right=0.97,top=0.945,bottom=0.64,width_ratios=[0.9,1,1,1,1,0.12],wspace=0.25)
# ---- A funnel
ax=fig.add_subplot(top[0]);ax.set_xlim(0,10);ax.set_ylim(0,100);ax.axis("off");ax.text(-0.5,100,"A",fontsize=9,fontweight="bold",va="top")
FUN=[("10,975","Variable repeats"),("4,013","Fig 1 outlier loci"),("2,435","Testable (1,578 lack\nusable methylation)"),("54","Flank shift")]
for i,(n,l) in enumerate(FUN):
    y=85-i*24;col="#A65E00" if i==3 else "#7F7F7F";ax.add_patch(FancyBboxPatch((1.5,y-6),7,12,boxstyle="round,pad=0.2",fc=col,ec="none"))
    ax.text(5,y+2,n,ha="center",va="center",color="w",fontweight="bold",fontsize=6.5);ax.text(5,y-3,l,ha="center",va="center",color="w",fontsize=5)
    if i<3: ax.annotate("",xy=(5,y-18+3),xytext=(5,y-9),arrowprops=dict(arrowstyle="-|>",color="k",lw=.6))
# ---- examples
def ex(j,d,rs,re_,k,cell,title):
    uh,up,f,hg,isal=matrix(j);ix,X,Y=b.build_XY(j);Lp=np.nanmax(X,axis=1).astype(float);pmap={int(p):i for i,p in enumerate(ix)}
    pers=(uh//2).astype(int);keep=np.array([p in pmap for p in pers]);f=f[keep];pers=pers[keep]
    reg=(up>=rs)&(up<=re_);hm=np.nanmean(f[:,reg],axis=1);pi=np.array([pmap[int(p)] for p in pers])
    best={}
    for r_,(p_,v_) in enumerate(zip(pi,hm)):
        if not np.isfinite(v_): continue
        if p_ not in best or (v_>best[p_][1] if d=="gain" else v_<best[p_][1]): best[p_]=(r_,v_)
    ps=np.array(sorted(best));M=np.array([f[best[p][0]] for p in ps]);Lq=Lp[ps]
    o=np.argsort(-Lq);topi=o[:k];resti=o[k:];rng=np.random.default_rng(1)
    cov=np.isfinite(M).mean(1);resti=resti[cov[resti]>0.5];restS=rng.choice(resti,min(22,len(resti)),replace=False);topS=topi[cov[topi]>0.5][:9]
    gs=cell.subgridspec(3,1,height_ratios=[1.1,1.6,0.8],hspace=0.12);col=GN if d=="gain" else LS
    a=fig.add_subplot(gs[0]);x=np.arange(len(up));a.plot(x,np.nanmean(M[resti],0),color="k",lw=.7);a.plot(x,np.nanmean(M[topi],0),color=col,lw=.9)
    ri=np.where(reg)[0];a.axvspan(ri.min(),ri.max(),color=col,alpha=.25,lw=0);r0=np.argmax(up>=0);a.axvline(r0,color="k",ls=":",lw=.6);a.set_ylim(0,1);a.set_xticks([]);a.set_title(title,fontsize=6)
    if j==J0: a.set_ylabel("Mean methylation")
    for nm,idxs,gsi in [("Reference alleles",restS,1),("Top alleles",topS,2)]:
        h=fig.add_subplot(gs[gsi]);h.imshow(M[idxs],aspect="auto",cmap="YlOrBr",vmin=0,vmax=1,interpolation="nearest");h.set_xticks([]);h.set_yticks([])
        h.axvline(r0-.5,color="k",ls=":",lw=.6)
        if j==J0: h.set_ylabel(nm,fontsize=5.5)
    h.set_xlabel("%d CpGs; top %d of %d persons"%(len(up),k,len(ix)),fontsize=5)
def pick(lo,hi):
    r=called[(called.m>=lo)&(called.m<=hi)].iloc[0];return r
ids=[int(1409)]
lin=called[(called.m>87.5)&(called.m<88.5)];ids.append(int(lin.idx.iloc[0]) if len(lin) else int(called[called.dir=="gain"].sort_values("m").idx.iloc[-2]))
ll=called[called.dir=="loss"].merge(eff[["idx","rest","delta"]],on="idx",how="left");cand=ll[(ll.rest>0.45)&(ll.rn>=8)&(ll.delta<-0.25)];print("loss candidates",len(cand));ll=cand if len(cand) else ll;l2=ll.sort_values("delta").iloc[0]
g2=called[(called.dir=="gain")&(~called.idx.isin(ids))].sort_values("m").iloc[-3]
ids+=[int(np.asarray(g2["idx"]).ravel()[0]),int(np.asarray(l2["idx"]).ravel()[0])];J0=1409
print("IDS",ids,[i in set(called.idx) for i in ids],len(ll),len(cand))
for n_,j in enumerate(ids):
    r=called[called.idx==j].iloc[0];ex(j,r.dir,r.rs,r.re,int(r.k),top[1+n_],"%s:%d\n%s in top alleles"%(r.chrom,int(bed[j][1]),r.dir.capitalize()))
# ---- middle row
mid=fig.add_gridspec(1,2,left=0.08,right=0.97,top=0.60,bottom=0.42,wspace=0.25,width_ratios=[1.3,1])
bg=eff[eff.called==0];cl=eff[eff.called==1]
a=fig.add_subplot(mid[0]);a.scatter(bg.delta,bg.score.clip(lower=0.3),s=3,color=GY);a.scatter(cl[cl.dir=="gain"].delta,cl[cl.dir=="gain"].score,s=7,color=GN,label="Gain (%d)"%(called.dir=="gain").sum());a.scatter(cl[cl.dir=="loss"].delta,cl[cl.dir=="loss"].score,s=7,color=LS,label="Loss (%d)"%(called.dir=="loss").sum())
a.set_yscale("log");a.axhline(4,color="k",ls="--",lw=.6);a.axvline(0,color="k",ls=":",lw=.6);a.set_xlim(-0.9,0.9);a.set_xlabel("Change in region methylation (top alleles vs rest)");a.set_ylabel("Test statistic (CpG-first score)");a.legend(frameon=False,loc="upper left");a.text(-.15,1.05,"C",transform=a.transAxes,fontsize=9,fontweight="bold")
a=fig.add_subplot(mid[1]);a.axis("off");a.text(0,1.02,"G",transform=a.transAxes,fontsize=9,fontweight="bold")
f1=set(pd.read_csv("outputs/fig1/outlier_allele_counts.csv",usecols=["idx"]).idx);f2=set(pd.read_csv(CA+"fig2_final_set_independent_INTERNAL.csv").idx);f3=set(called.idx)
from scipy.optimize import brentq
def lens(r1,r2,d):
    if d>=r1+r2: return 0.0
    if d<=abs(r1-r2): return np.pi*min(r1,r2)**2
    a1=r1*r1*np.arccos((d*d+r1*r1-r2*r2)/(2*d*r1));a2=r2*r2*np.arccos((d*d+r2*r2-r1*r1)/(2*d*r2));return a1+a2-0.5*np.sqrt((-d+r1+r2)*(d+r1-r2)*(d-r1+r2)*(d+r1+r2))
def dist(r1,r2,ov):
    if ov>=0.999*np.pi*min(r1,r2)**2: return abs(r1-r2)+1e-6
    return brentq(lambda d:lens(r1,r2,d)-ov,abs(r1-r2)+1e-9,r1+r2-1e-9) if ov>0 else r1+r2+0.05
S=[len(f1),len(f2),len(f3)];sc_=9.0/np.sqrt(S[0]/np.pi)/2;R=[np.sqrt(s/np.pi)*sc_ for s in S]
o12=len(f1&f2);o13=len(f1&f3);o23=len(f2&f3)
d12=dist(R[0],R[1],o12*sc_**2);d13=dist(R[0],R[2],o13*sc_**2);d23=dist(R[1],R[2],o23*sc_**2)
P1=np.array([0.0,0.0]);P2=np.array([d12,0.0]);cx=(d12**2+d13**2-d23**2)/(2*d12);cy=np.sqrt(max(d13**2-cx**2,0));P3=np.array([cx,-cy])
for P,r_,c_ in [(P1,R[0],BL),(P2,R[1],OR),(P3,R[2],GN)]: a.add_patch(Circle(P,r_,fc=c_,alpha=.4,ec=c_,lw=.6))
a.set_xlim(-R[0]-.3,d12+R[1]+.3);a.set_ylim(-R[0]-1.2,R[0]+1.6);a.set_aspect("equal")
a.text(P1[0]-R[0]*.35,P1[1]+R[0]*.2,"%d"%len(f1-f2-f3),ha="center",fontsize=7)
a.text(0.5,-R[0]-0.7,"Fig 1 only %d | Fig 2 only %d | Fig 3 only %d\n1∩2 %d (excl. 3) | 1∩3 %d (excl. 2) | 2∩3 %d (excl. 1) | all three %d"%(len(f1-f2-f3),len(f2-f1-f3),len(f3-f1-f2),len((f1&f2)-f3),len((f1&f3)-f2),len((f2&f3)-f1),len(f1&f2&f3)),ha="center",fontsize=5,transform=a.transData)
a.text(P1[0],P1[1]+R[0]+.3,"Fig 1: outlier repeats (n=%d)"%len(f1),ha="center",color=BL,fontsize=6);a.text(P2[0]+.5,P2[1]+R[1]+.3,"Fig 2: length-dependent\n(n=%d)"%len(f2),ha="center",color="#B07800",fontsize=6);a.text(P3[0],P3[1]-R[2]-.4,"Fig 3: flank shift (n=%d)"%len(f3),ha="center",color=GN,fontsize=6);a.text(d12+R[1],-R[0]-1.0,"areas to scale",fontsize=5,color="gray",ha="right")
# ---- bottom E/F
def block(feats,x0,x1,tag,ttl):
    gsb=fig.add_gridspec(1,2,left=x0,right=x1,top=0.34,bottom=0.09,width_ratios=[1.3,1],wspace=0.55);n=len(feats);y=np.arange(n)[::-1]
    a=fig.add_subplot(gsb[0]);fg=FS[FS.group=="gain"].set_index("feature");fl=FS[FS.group=="loss"].set_index("feature");fa=FA.set_index("feature")
    a.barh(y+.27,[fg.loc[f_,"pct_group"] for f_ in feats],.26,color=BL);a.barh(y,[fl.loc[f_,"pct_group"] for f_ in feats],.26,color=OR);a.barh(y-.27,[fg.loc[f_,"pct_other"] for f_ in feats],.26,color=GY)
    a.set_yticks(y);a.set_yticklabels(feats);a.set_xlabel("%% of loci");a.set_title(ttl,fontsize=7);a.text(-.5 if tag=="F" else -.62,1.03,tag,transform=a.transAxes,fontsize=9,fontweight="bold")
    c=fig.add_subplot(gsb[1])
    for tbl,off,col in [(fg,.2,BL),(fl,-.2,OR)]:
        c.errorbar([tbl.loc[f_,"OR"] for f_ in feats],y+off,xerr=[[tbl.loc[f_,"OR"]-tbl.loc[f_,"lo"] for f_ in feats],[tbl.loc[f_,"hi"]-tbl.loc[f_,"OR"] for f_ in feats]],fmt="o",ms=2.5,color=col,lw=.7)
        for f_,yy in zip(feats,y+off):
            p_=tbl.loc[f_,"p"];s_="***" if p_<.001 else "**" if p_<.01 else "*" if p_<.05 else ""
            if s_: c.text(tbl.loc[f_,"hi"]*1.15,yy,s_,fontsize=5,va="center",color=col)
    c.set_xscale("log");c.axvline(1,color="gray",ls="--",lw=.6);c.set_yticks(y);c.set_yticklabels([]);c.set_xlabel("OR vs testable (95% CI)")
block(["Promoter","5\u2032 UTR","Exon","Intron","3\u2032 UTR","Intergenic","CpG island","Prom. + island","In Fig 2 final set"],0.12,0.52,"E","Genomic feature")
block(["Motif with A/T","Motif without A/T","Motif with CpG","Motif without CpG","Motif CG","Motif CCG","Motif AC","Motif AGGG"],0.64,0.99,"F","Canonical motif")
import matplotlib.patches as mp
fig.legend(handles=[mp.Patch(color=BL,label="Gain-dominant (n=%d)"%(called.dir=="gain").sum()),mp.Patch(color=OR,label="Loss-dominant (n=%d)"%(called.dir=="loss").sum()),mp.Patch(color=GY,label="Testable, no flank shift (n=%d)"%int(FA.n_other.iloc[0]))],loc="lower center",ncol=3,frameon=False,bbox_to_anchor=(0.5,-0.005))
fig.text(0.5,0.022,"* P<0.05, ** P<0.01, *** P<0.001 (Fisher, vs testable)",ha="center",fontsize=6)
fig.savefig(FG+"fig3v18_composed.png",dpi=400);fig.savefig(FG+"fig3v18_composed.pdf");print("saved",ids,len(eff),eff.called.sum())
