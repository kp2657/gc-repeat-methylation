"""358: Fig 3 in the v14_composed layout, CpG-first set (54 loci). A funnel + 4 example loci; C score vs effect; D region size vs |effect|; G Venn (Fig1/Fig2/Fig3); E genomic features; F motif. Writes outputs/figs/fig3v19_composed.png/.pdf"""
import os,glob,numpy as np,pandas as pd
os.chdir(os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline"))
src=open("312_fig3_examples.py").read();src=src[:src.index("from matplotlib.colors")];exec(src)
import matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch,Circle
CA="outputs/cpg_all/";FG="outputs/figs/"
plt.rcParams.update({"font.size":7,"axes.titlesize":7,"axes.labelsize":7,"xtick.labelsize":6,"ytick.labelsize":6,"legend.fontsize":6,"pdf.fonttype":42,"axes.spines.top":False,"axes.spines.right":False})
GN="#009E73";LS="#CC79A7";BL="#0072B2";OR="#E69F00";GY="#B3B3B3"
called=pd.read_csv(CA+"fig3_final_tierA_INTERNAL.csv");called["m"]=called["score"]
eff=pd.concat([pd.read_csv(f) for f in glob.glob(CA+"effect2_s*_INTERNAL.csv")]).drop_duplicates("idx");eff=eff[eff.delta.notna()].copy();eff["sd"]=np.where(eff.dir=="gain",eff.delta,-eff.delta)
FS=pd.read_csv(CA+"fig3_EF_split_tierA_INTERNAL.csv");FA=pd.read_csv(CA+"fig3_AEF_features_tierA_INTERNAL.csv")
fig=plt.figure(figsize=(7.5,12.0));
top=fig.add_gridspec(1,6,left=0.04,right=0.97,top=0.965,bottom=0.625,width_ratios=[0.9,1,1,1,1,0.12],wspace=0.25)
# ---- A funnel
ax=fig.add_subplot(top[0]);ax.set_xlim(0,10);ax.set_ylim(0,100);ax.axis("off");ax.text(-0.5,100,"A",fontsize=9,fontweight="bold",va="top");fig.canvas.draw();_y=fig.transFigure.inverted().transform(ax.transData.transform((0,100)))[1];fig.text(0.165,_y,"B",fontsize=9,fontweight="bold",va="top")
FUN=[("10,975","Variable repeats"),("4,013","Fig 1 outlier loci,\nall scanned"),("180","Called, paired\nscan (FDR 5%)"),("116","SNP-independent")]
for i,(n,l) in enumerate(FUN):
    y=85-i*24;col="#A65E00" if i==3 else "#7F7F7F";ax.add_patch(FancyBboxPatch((1.5,y-6),7,12,boxstyle="round,pad=0.2",fc=col,ec="none"))
    ax.text(5,y+2,n,ha="center",va="center",color="w",fontweight="bold",fontsize=6.5);ax.text(5,y-3,l,ha="center",va="center",color="w",fontsize=5)
    if i<3: ax.annotate("",xy=(5,y-18+3),xytext=(5,y-9),arrowprops=dict(arrowstyle="-|>",color="k",lw=.6))
# ---- examples
def stitch(v):
    v=np.array(v,float);m=np.isfinite(v)
    if 0<m.sum()<len(v): v[~m]=np.interp(np.where(~m)[0],np.where(m)[0],v[m])
    return v
def fillg(M):
    M=np.array(M,float)
    for r in range(M.shape[0]):
        v=M[r];m=np.isfinite(v)
        if 0<m.sum()<len(v): v[~m]=np.interp(np.where(~m)[0],np.where(m)[0],v[m])
    return M
def ex(j,d,rs,re_,k,cell,title):
    uh,up,f,hg,isal=matrix(j);ix,X,Y=b.build_XY(j);X=np.asarray(X,float);Lp=np.nanmax(X,axis=1);pmap={int(p):i for i,p in enumerate(ix)}
    pers=(uh//2).astype(int);hp=(uh%2).astype(int);keep=np.array([p in pmap for p in pers]);f=f[keep];pers=pers[keep];hp=hp[keep]
    reg=(up>=rs)&(up<=re_);pi=np.array([pmap[int(p)] for p in pers]);lg=np.where(X[:,1]>X[:,0],1,0)
    o=np.argsort(-Lp,kind="stable");top=np.zeros(len(ix),bool);top[o[:k]]=True
    islong=(hp==lg[pi]);cov=np.isfinite(f).mean(1)
    for thr in (0.5,0.3,0.1):
        Mt=f[top[pi]&islong&(cov>thr)];Mr=f[(~top[pi])&(cov>thr)]
        if len(Mt)>=3: break
    rng=np.random.default_rng(1);restS=rng.choice(len(Mr),min(24,len(Mr)),replace=False);topS=rng.choice(len(Mt),min(9,len(Mt)),replace=False)
    gs=cell.subgridspec(5,1,height_ratios=[1.1,0.067*len(restS),0.067*len(topS),0.9,1.3],hspace=0.16);col=GN if d=="gain" else LS
    a=fig.add_subplot(gs[0]);x=np.arange(len(up));a.fill_between(x,stitch(np.nanpercentile(Mr,25,0)),stitch(np.nanpercentile(Mr,75,0)),color="k",alpha=.12,lw=0);a.plot(x,stitch(np.nanmean(Mr,0)),color="k",lw=.7);a.plot(x,stitch(np.nanmean(Mt,0)),color=col,lw=.9)
    ri=np.where(reg)[0];a.axvspan(ri.min(),ri.max(),color=col,alpha=.2,lw=0);r0=np.argmax(up>=0);a.axvline(r0,color="k",ls=":",lw=.6);a.set_ylim(0,1);a.set_xticks([]);a.set_title(title,fontsize=6)
    if j==J0: a.set_ylabel("Mean methylation")
    for nm,Mm,idxs,gsi in [("Rest",Mr,restS,1),("Top long hap.",Mt,topS,2)]:
        h=fig.add_subplot(gs[gsi]);h.imshow(fillg(Mm[idxs]),aspect="auto",cmap="YlOrBr",vmin=0,vmax=1,interpolation="nearest");h.set_xticks([]);h.set_yticks([]);h.axvline(r0-.5,color="k",ls=":",lw=.6)
        if j==J0: h.set_ylabel(nm,fontsize=5,labelpad=1)
    h.set_xlabel("%d CpGs; top %d of %d persons"%(len(up),k,len(ix)),fontsize=5)
    hl=X[pi,hp];rm=np.nanmean(np.where(np.isfinite(f[:,reg]),f[:,reg],np.nan),axis=1) if reg.sum()>0 else np.full(len(hl),np.nan)
    ok=np.isfinite(hl)&np.isfinite(rm)&(hl>0);sa=fig.add_subplot(gs[4])
    rr=ok&~(top[pi]&islong);tt=ok&top[pi]&islong
    sa.scatter(hl[rr],rm[rr],s=0.8,c="#999999",alpha=.25,lw=0,rasterized=True);sa.scatter(hl[tt],rm[tt],s=3,c=col,alpha=.8,lw=0)
    sa.set_xscale("log");sa.set_ylim(-0.03,1.03);sa.tick_params(labelsize=5,length=2);sa.set_xlabel("Repeat length (bp)",fontsize=5)
    for _sp in ("top","right"): sa.spines[_sp].set_visible(False)
    if j==J0: sa.set_ylabel("Region methylation",fontsize=5.5)
    else: sa.set_yticklabels([])
T=called.merge(eff[["idx","delta","rest","top"]],on="idx")
ids=[1409,10318]
g_=T[(T.dir=="gain")&(~T.idx.isin(ids))&(T.rn>=8)&(T.delta>=0.4)].sort_values("score",ascending=False);ids.append(int(g_.idx.iloc[0]))
l_=T[(T.dir=="loss")&(T.rn>=8)&(T.delta<=-0.3)&(T.rest>0.45)].sort_values("score",ascending=False);print("loss candidates",len(l_));ids.append(int(l_.idx.iloc[0]))
J0=1409
ids=list(ids[:3])+[5054];print("IDS",ids)
for n_,j in enumerate(ids):
    r=called[called.idx==j].iloc[0];ex(j,r.dir,r.rs,r.re,int(r.k),top[1+n_],"%s:%d\n%s in top persons"%(r.chrom,int(bed[j][1]),r.dir.capitalize()))
# ---- middle row
mid=fig.add_gridspec(1,2,left=0.08,right=0.97,top=0.585,bottom=0.43,wspace=0.25,width_ratios=[1.3,1])
bg=eff[eff.called==0];cl=eff[eff.called==1]
a=fig.add_subplot(mid[0]);a.scatter(bg.delta,bg.score.clip(lower=0.3),s=3,color=GY);a.scatter(cl[cl.dir=="gain"].delta,cl[cl.dir=="gain"].score,s=7,color=GN,label="Gain (%d)"%(called.dir=="gain").sum());a.scatter(cl[cl.dir=="loss"].delta,cl[cl.dir=="loss"].score,s=7,color=LS,label="Loss (%d)"%(called.dir=="loss").sum())
a.set_yscale("log");a.axhline(3.5,color="k",ls="--",lw=.6);a.axvline(0,color="k",ls=":",lw=.6);a.set_xlim(-0.9,0.9);a.set_xlabel("Change in region methylation (long haplotype of top persons vs rest)");a.set_ylabel("Test statistic (paired score)");a.legend(frameon=False,loc="upper left");a.text(-.15,1.05,"C",transform=a.transAxes,fontsize=9,fontweight="bold")
a=fig.add_subplot(mid[1]);a.axis("off");a.text(0,1.02,"G",transform=a.transAxes,fontsize=9,fontweight="bold")
f1=set(pd.read_csv("outputs/fig1/outlier_allele_counts.csv",usecols=["idx"]).idx)&set((lambda d:d[~d.chrom.astype(str).isin(["chrX","chrY","X","Y","chrM"])])(pd.read_pickle("/home/jupyter/paired2_all.pkl")).idx);f2=set(pd.read_csv(CA+"fig2_final_set_independent_INTERNAL.csv").idx);f3=set(called.idx)
from scipy.optimize import brentq
def lens(r1,r2,d):
    if d>=r1+r2: return 0.0
    if d<=abs(r1-r2): return np.pi*min(r1,r2)**2
    a1=r1*r1*np.arccos((d*d+r1*r1-r2*r2)/(2*d*r1));a2=r2*r2*np.arccos((d*d+r2*r2-r1*r1)/(2*d*r2));return a1+a2-0.5*np.sqrt((-d+r1+r2)*(d+r1-r2)*(d-r1+r2)*(d+r1+r2))
def dist(r1,r2,ov):
    if ov>=0.999*np.pi*min(r1,r2)**2: return abs(r1-r2)+1e-6
    return brentq(lambda d:lens(r1,r2,d)-ov,abs(r1-r2)+1e-9,r1+r2-1e-9) if ov>0 else r1+r2+0.05
S=[len(f2),len(f3)];sc_=9.0/np.sqrt(S[0]/np.pi)/2;R=[np.sqrt(s/np.pi)*sc_ for s in S]
o23=len(f2&f3);d23=dist(R[0],R[1],o23*sc_**2)
P2=np.array([0.0,0.0]);P3=np.array([d23,0.0])
for P,r_,c_ in [(P2,R[0],OR),(P3,R[1],GN)]: a.add_patch(Circle(P,r_,fc=c_,alpha=.4,ec=c_,lw=.6))
a.set_xlim(-R[0]-.3,d23+R[1]+.3);a.set_ylim(-R[0]-1.6,R[0]+1.6);a.set_aspect("equal")
a.text(P2[0]-R[0]*.4,P2[1],"%d"%len(f2-f3),ha="center",va="center",fontsize=7)
a.text(P3[0]+R[1]*.4,P3[1],"%d"%len(f3-f2),ha="center",va="center",fontsize=7)
a.text((P2[0]+P3[0])/2+0.3,0,"%d"%o23,ha="center",va="center",fontsize=6)
a.text(P2[0],R[0]+.3,"Fig 2: length-dependent (n=%d)"%len(f2),ha="center",color="#B07800",fontsize=6)
a.text(P3[0],-R[1]-.4,"Fig 3: flank shift (n=%d)"%len(f3),ha="center",color=GN,fontsize=6)
a.text((P2[0]+P3[0])/2,-R[0]-1.2,"Overlap Fig 2 and Fig 3: %d of %d Fig 3 loci (areas to scale)"%(o23,len(f3)),ha="center",fontsize=5)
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
block(["Promoter","5\u2032 UTR","Exon","Intron","3\u2032 UTR","Intergenic","CpG island","Prom. + island"],0.12,0.52,"E","Genomic feature")
block(["Motif with A/T","Motif without A/T","Motif with CpG","Motif without CpG","Motif CG","Motif CCG","Motif AC","Motif AGGG"],0.64,0.99,"F","Canonical motif")
import matplotlib.patches as mp
fig.legend(handles=[mp.Patch(color=BL,label="Gain-dominant (n=%d)"%(called.dir=="gain").sum()),mp.Patch(color=OR,label="Loss-dominant (n=%d)"%(called.dir=="loss").sum()),mp.Patch(color=GY,label="Testable, no flank shift (n=%d)"%int(FA.n_other.iloc[0]))],loc="lower center",ncol=3,frameon=False,bbox_to_anchor=(0.5,-0.005))
fig.text(0.5,0.022,"* P<0.05, ** P<0.01, *** P<0.001 (Fisher, vs testable)",ha="center",fontsize=6)
fig.savefig(FG+"fig3v19_composed.png",dpi=400);fig.savefig(FG+"fig3v19_composed.pdf");print("saved",ids,len(eff),eff.called.sum())
