import os,sys; HERE=os.path.dirname(os.path.abspath(__file__))+"/"; sys.path.insert(0,HERE); from config import IN,OUT,THRESH
# Figure 1 (combined): A funnel, B variability filter, C outlier-rule schematic, D real example loci, E class within 1 kb, F paired features, G forest.
import os,sys,json,numpy as np,pandas as pd
pass; from figlib import *
from matplotlib.colors import LogNorm
from matplotlib.gridspec import GridSpec,GridSpecFromSubplotSpec
from matplotlib.patches import FancyBboxPatch
BAND="#CC79A7"
C=OUT; FIG=OUT+"figs/"
exec(open(HERE+"features_lib.py").read())
P=IN+"trgt_parsed/"
res={}
m=pd.read_pickle(IN+"merged_catalog2.pkl"); dd=pd.read_csv(IN+"str_dist_raw_all.csv"); u=pd.read_csv(C+"fig1/outlier_calls_v4.csv"); yF=u["outlier"].values.astype(bool); F,islF,tssF,utrF=features(m,dd)
# reproducible Variable set (00_variable_set.py): SD >= 1 repeat unit or ≥ 0.2% outlier alleles per 3,000
fl=pd.read_csv(C+"fig1/variable_repeat_flags.csv"); fin0=pd.read_csv(IN+"final_outlier_calls.csv"); vm=fl.variable.values[fin0.idx.values].astype(bool); N_VAR=int(fl.variable.sum())
def cls_of(isl_,tss_,utr_): return np.select([tss_&isl_,tss_&~isl_,isl_&~tss_,utr_&~tss_&~isl_],["promoter + island","promoter only (TSS)","island only","5' UTR only"],"no feature within 1 kb")
ORDER_C=["promoter + island","promoter only (TSS)","island only","5' UTR only","no feature within 1 kb"]
mfull=m; m=m[vm].reset_index(drop=True); isl=np.asarray(islF,bool)[vm]; tss=np.asarray(tssF,bool)[vm]; utr=np.asarray(utrF,bool)[vm]; y=yF[vm]
for nm_,msk in [("Variable repeats",np.ones(len(y),bool)),("Outlier repeats",y)]:
    cc=pd.Series(cls_of(isl[msk],tss[msk],utr[msk])).value_counts(); res[nm_]=dict({k:int(cc.get(k,0)) for k in ORDER_C},n=int(msk.sum()))
di0=dd.iloc[fin0.idx.values].reset_index(drop=True); assert np.array_equal(di0["island"].values<1000,np.asarray(islF,bool)),"island alignment"
isl0=(di0["island"].values==0)[vm]; cpgm=np.array(["CG" in (s_+s_) for s_ in mfull.CanonicalMotif.values])[vm]
print("variable loci analysed",len(y),"outlier",int(y.sum()),"variable by rule",N_VAR)
# ---- screened-set features (stage-1 loci merged with the GC-rich catalog table)
L=pd.read_csv(IN+"trgt_s1_parsed/loci.tsv",sep=chr(9),header=None,names=["chrom","s","e","mot","i"]); z=np.load(IN+"trgt_s1_parsed/locus_stats_units_v2.npz"); L["valid"]=z["valid"].astype(bool)
g0=pd.read_csv(IN+"build/gcrich_loci.tsv.gz",sep=chr(9)).drop_duplicates(["chrom","start_0based","end_1based"]); S=L[L.valid].merge(g0,left_on=["chrom","s","e"],right_on=["chrom","start_0based","end_1based"],how="left")
sc_isl=sc_tss=np.nan
def props(msize,size,pure,inter):
    r={}
    for k in [2,3,4,5]: r[("Motif size","%d bp"%k)]=(msize==k).mean()*100
    r[("Motif size","6+ bp")]=(msize>=6).mean()*100
    for lab,lo,hi in [("≤ 15",0,15),("16–30",16,30),("31–60",31,60),("> 60",61,10**9)]: r[("Reference length (bp)",lab)]=((size>=lo)&(size<=hi)).mean()*100
    r[("Repeat purity","pure")]=(pure>=1.0).mean()*100; r[("Repeat purity","interrupted")]=(pure<1.0).mean()*100
    r[("Genomic element","intergenic")]=inter.mean()*100
    return r
mm=S.GencodeGeneRegion.notna(); pS=props(S.CanonicalMotif[mm].str.len().values,S.ReferenceRegionSize[mm].values,S.ReferenceRepeatPurity[mm].values,(S.GencodeGeneRegion[mm]=="intergenic").values)
ms=m.CanonicalMotif.str.len().values; sz=m.ReferenceRegionSize.values; pu=m.ReferenceRepeatPurity.values; it=(m.GencodeGeneRegion.values=="intergenic")
pV=props(ms,sz,pu,it); pO=props(ms[y],sz[y],pu[y],it[y])
pS[("Genomic element","CpG island intersecting")]=(S.cpgi_distance_bp==0).mean()*100
pV[("Genomic element","CpG island intersecting")]=isl0.mean()*100; pO[("Genomic element","CpG island intersecting")]=isl0[y].mean()*100
dS_=S.cpgi_distance_bp.values; pS[("Genomic element","CpG island 1 kb only")]=((dS_>0)&(dS_<1000)).mean()*100
pV[("Genomic element","CpG island 1 kb only")]=(isl&~isl0).mean()*100; pO[("Genomic element","CpG island 1 kb only")]=(isl&~isl0)[y].mean()*100
cm_S=np.array(["CG" in (s_+s_) for s_ in S.CanonicalMotif.fillna("").values])
for P_,a_ in [(pS,cm_S.mean()*100),(pV,cpgm.mean()*100),(pO,cpgm[y].mean()*100)]: P_[("Motif CpG","has CpG")]=a_; P_[("Motif CpG","no CpG")]=100-a_
pd.DataFrame({"Screened":pS,"Variable":pV,"Outlier":pO}).round(1).to_csv(C+"tables/TableS6_feature_proportions_by_set.csv")
# ---- figure
fig=plt.figure(figsize=(8.4,8.6)); gs=GridSpec(2,1,figure=fig,height_ratios=[1.12,1.0],hspace=0.28,left=0.03,right=0.985,bottom=0.07,top=0.985); blk=GridSpecFromSubplotSpec(2,2,subplot_spec=gs[0],width_ratios=[1,3.6],wspace=0.22,hspace=0.55)
# A vertical funnel
axA=fig.add_subplot(blk[:,0]); axA.set_xlim(0,100); axA.set_ylim(0,100); axA.axis("off")
boxes=[("5,599,658","TRExplorer catalog",GRY,"k"),("139,660","GC-rich repeats",GRY,"k"),("89,753","Screened repeats",SKY,"k"),(format(N_VAR,","),"Variable repeats",BLUE,"w"),(format(int(y.sum()),","),"Outlier repeats",ORG,"k")]
rules=["motif GC ≥ 75%","mappable regions,\nclean flanks","1,500 genomes:\nSD ≥1 unit or\n≥0.2% outlier\nalleles","longest ≥5×\n90th pct or\ngap ≥5× spread"]
bh=12.5; gp=(100-5*bh)/4
for i,(n,l,c_,tc) in enumerate(boxes):
    y0=100-(i+1)*bh-i*gp; axA.add_patch(FancyBboxPatch((0,y0),50,bh,boxstyle="round,pad=0,rounding_size=1.2",fc=c_,ec="none"))
    axA.text(25,y0+bh*0.64,n,ha="center",va="center",fontsize=8,fontweight="bold",color=tc); axA.text(25,y0+bh*0.27,l,ha="center",va="center",fontsize=6.5,color=tc)
    if i<4:
        axA.annotate("",xy=(25,y0-gp+0.4),xytext=(25,y0-0.4),arrowprops=dict(arrowstyle="-|>",color="#333333",lw=0.9)); axA.text(54,y0-gp/2,rules[i],ha="left",va="center",fontsize=6.3,color="#333333")
import seaborn as sns
from scipy.ndimage import gaussian_filter
cmap_=sns.color_palette("mako_r",as_cmap=True); cmap_.set_bad("white")
# C schematic: three distributions
cg=GridSpecFromSubplotSpec(1,3,subplot_spec=blk[0,1],wspace=0.25); r3=np.random.default_rng(5); bulk=np.clip(r3.normal(10,3,70),3,19); jit=r3.uniform(-0.3,0.3,70)
med=np.median(bulk); q1,q3=np.percentile(bulk,[25,75]); iqr=q3-q1; p90s=np.percentile(bulk,90); bmax=bulk.max()
E2=46; E3=[34,40]
cases=[("Not an outlier",[24]),("Longest allele ≥ 5× the 90th pct",[E2]),("Empty gap ≥ 5× bulk spread",E3)]
axCs=[]
for i,(ttl,extra) in enumerate(cases):
    ax=fig.add_subplot(cg[i]); axCs.append(ax); ax.scatter(bulk,jit,s=12,color=GRY,lw=0)
    ax.scatter(extra,np.zeros(len(extra)),s=16,color=(GRY if i==0 else ORG),lw=0)
    ax.plot([p90s,p90s],[-0.45,0.45],color="#444444",lw=0.9,ls="--")
    ax.axvspan(med,med+iqr,color=BAND,alpha=0.35,lw=0,zorder=0); ax.plot([med,med+iqr],[-0.75,-0.75],color="k",lw=1.4)
    if i==0:
        ax.text(p90s+0.8,0.62,"90th pct",fontsize=FS,ha="left",va="center"); ax.text(med+iqr+0.8,-0.75,"bulk spread",fontsize=FS,va="center",ha="left")
    if i==1: ax.annotate("",xy=(E2,1.0),xytext=(p90s,1.0),arrowprops=dict(arrowstyle="<->",color=BLUE,lw=1)); ax.text((E2+p90s)/2,1.18,"≥ 5× the 90th pct",fontsize=FS,ha="center",va="bottom",color=BLUE)
    if i==2: ax.annotate("",xy=(E3[0],1.0),xytext=(bmax,1.0),arrowprops=dict(arrowstyle="<->",color=GRN,lw=1)); ax.text((E3[0]+bmax)/2,1.18,"≥ 5× bulk spread",fontsize=FS,ha="center",va="bottom",color=GRN)
    if i>0: ax.text(28,-1.1,"//",fontsize=FS,ha="center",va="center",bbox=dict(fc="white",ec="none",pad=0.5),clip_on=False)
    if i>0: ax.text(28,-1.1,"//",fontsize=FS,ha="center",va="center",bbox=dict(fc="white",ec="none",pad=0.5),clip_on=False)
    ax.set_ylim(-1.1,1.9); ax.set_xlim(0,50); ax.set_yticks([]); ax.set_xticks([]); ax.set_title(ttl,fontsize=FS,loc="left",pad=3)
    ax.spines[["top","right","left"]].set_visible(False)
    if i==0: ax.set_xlabel("allele length",fontsize=8,labelpad=2)
# D real example loci
fin=pd.read_csv(IN+"final_outlier_calls.csv"); gg=pd.read_csv(C+"fig1/outlier_calls_v4.csv")
Lg=np.load(P+"long_len_loci_major.npy",mmap_mode="r"); Sh=np.load(P+"short_len_loci_major.npy",mmap_mode="r")
bd=[l.rstrip().split(chr(9)) for l in open(IN+"trgt_v2/adv12034.trgt.bed")]; mlen=np.array([len(b_[3].split("MOTIFS=")[1].split(";")[0].split(",")[0]) for b_ in bd])
d=fin.copy(); d["gap"]=gg.gap_up.values; d["gene"]=mfull.GencodeGeneName.values; d["motif"]=mfull.CanonicalMotif.values
exs=[76,2107,4810]; dg=GridSpecFromSubplotSpec(1,3,subplot_spec=blk[1,1],wspace=0.3); axD0=None
for i,j in enumerate(exs):
    ax=fig.add_subplot(dg[i]); al=np.concatenate([np.asarray(Lg[j],float),np.asarray(Sh[j],float)]); al=al[np.isfinite(al)&(al>0)]/mlen[j]
    bins=np.linspace(al.min(),al.max()+1e-9,45) if al.max()-al.min()>45 else np.arange(np.floor(al.min())-0.5,np.ceil(al.max())+1.5,1)
    ax.hist(al,bins=bins,color=GRY,edgecolor="white",linewidth=0.2); ax.set_yscale("log"); ax.set_ylim(0.25,len(al)*3); p90=np.percentile(al,90); r=d.loc[d.idx==j].iloc[0]; ax.axvline(p90,color="#444444",ls="--",lw=0.8)
    md=np.median(al); a1,a3=np.percentile(al,[25,75]); sc=max(a3-a1,1.0); ax.axvspan(md,md+sc,color=BAND,alpha=0.4,lw=0,zorder=3)
    if i==1: ax.annotate("",xy=(al.max(),4),xytext=(p90,4),arrowprops=dict(arrowstyle="<->",color=BLUE,lw=1)); ax.text((al.max()+p90)/2,25,"%.0f× the 90th pct"%r.r_p90,ha="center",va="bottom",fontsize=FS,color=BLUE)
    if i==2: srt=np.sort(al[al>md]); allv=np.concatenate([[md],srt]); gi=np.diff(allv).argmax(); ax.annotate("",xy=(allv[gi+1],4),xytext=(allv[gi],4),arrowprops=dict(arrowstyle="<->",color=GRN,lw=1)); ax.text(allv[gi],25,"%.0f× spread"%r.gap,ha="left",va="bottom",fontsize=FS,color=GRN)
    ax.text(0,1.03,"$\\it{%s}$, %s repeat"%(r.gene,r.motif),transform=ax.transAxes,fontsize=FS,va="bottom")
    ax.tick_params(labelsize=FS,length=2); ax.spines[["top","right"]].set_visible(False); ax.set_xlabel("length (repeat units)",fontsize=8,labelpad=3)
    if i==0: ax.set_ylabel("alleles (log scale)",fontsize=8,labelpad=3); axD0=ax; ax.plot([],[],color="#444444",ls="--",lw=0.8,label="90th pct"); ax.plot([],[],color=BAND,lw=6,alpha=0.5,label="bulk spread"); ax.legend(frameon=False,fontsize=FS,loc="upper right",handlelength=1.2)
# tests for starred features
from scipy.stats import fisher_exact
def ft(mask):
    a=int(mask[y].sum()); b=int(y.sum())-a; c=int(mask[~y].sum()); d=int((~y).sum())-c
    orr,p=fisher_exact([[a,b],[c,d]]); se=np.sqrt(1/a+1/b+1/c+1/d); return orr,p,orr*np.exp(-1.96*se),orr*np.exp(1.96*se),a
isl_=np.asarray(isl,bool); tss_=np.asarray(tss,bool)
T={"Promoter + island":ft(isl_&tss_),"CpG island within 1 kb":ft(isl_),"TSS within 1 kb":ft(tss_),"CpG island intersecting":ft(isl0),"CpG island within 1 kb, not intersecting":ft(isl_&~isl0),"CpG in repeat motif":ft(cpgm)}
pd.DataFrame([dict(feature=k,OR=v[0],lo=v[2],hi=v[3],p_fisher=v[1],n_outlier_with=v[4]) for k,v in T.items()]).to_csv(C+"tables/TableS7_feature_tests.csv",index=False)
print("intersect n",int(isl0.sum()),"of",len(isl0),"| within1kb",int(isl_.sum()),"| CpG motif n",int(cpgm.sum()))
print({k:(round(v[0],2),v[1],v[4]) for k,v in T.items()})
# promoter / island INTERSECTION (09_promoter_island.py): promoter = RefSeq NM_ TSS -1000/+100 (strand-aware); island = UCSC CpG island
Q=pd.read_csv(C+"fig1/locus_promoter_island.csv"); Q["chrom"]=Q.chrom.astype(str)
def flags(df):
    k=df[["chrom","start_0based","end_1based"]].copy(); k["chrom"]=k.chrom.astype(str); k=k.merge(Q,how="left",on=["chrom","start_0based","end_1based"])
    return k.island_intersect.fillna(False).values.astype(bool),k.promoter_intersect.fillna(False).values.astype(bool)
Sg=S[S.start_0based.notna()].reset_index(drop=True); iS,prS=flags(Sg); iV,prV=flags(m)
ordE=["Promoter + island","Promoter only","Island only","Neither"]
def cl4(i_,p_): return np.select([p_&i_,p_&~i_,i_&~p_],ordE[:3],ordE[3])
res2={"Screened repeats":pd.Series(cl4(iS,prS)).value_counts(),"Variable repeats":pd.Series(cl4(iV,prV)).value_counts(),"Outlier repeats":pd.Series(cl4(iV[y],prV[y])).value_counts()}
print("class counts",{k:res2[k].to_dict() for k in res2},"screened rows",len(Sg))
from scipy.stats import fisher_exact
def fish(x,y_):
    a_=(x&y_).sum();b_=(x&~y_).sum();c_=(~x&y_).sum();e_=(~x&~y_).sum(); o_,p_=fisher_exact([[a_,b_],[c_,e_]]); se=np.sqrt(1/a_+1/b_+1/c_+1/e_); return o_,p_,o_*np.exp(-1.96*se),o_*np.exp(1.96*se),int(a_)
T2={"Promoter + island":fish(iV&prV,y),"CpG island":fish(iV,y),"Promoter":fish(prV,y)}; print("tests",T2)
pd.DataFrame(T2,index=["OR","p_fisher","ci_lo","ci_hi","n_outliers_with"]).T.to_csv(C+"tables/TableS7_feature_tests.csv")
for P_,(i_,p_) in [(pS,(iS,prS)),(pV,(iV,prV)),(pO,(iV[y],prV[y]))]:
    P_[("Genomic element","CpG island intersecting")]=i_.mean()*100; P_[("Genomic element","Promoter")]=p_.mean()*100; P_[("Genomic element","Promoter + island")]=(i_&p_).mean()*100
# E paired bars (three intersection sets) | F forest   (one row)
rowg=GridSpecFromSubplotSpec(1,2,subplot_spec=gs[1],width_ratios=[0.85,1.5],wspace=0.08)
# density of variable repeats on the two outlier criteria (no outlier colouring)
axDen=fig.add_subplot(rowg[0]); xv_=np.log10(np.clip(fin.r_p90.values[vm],1,None)); yv_=np.log10(np.clip(gg.gap_up.values[vm],0.03,None))
Hc2,_a,_b=np.histogram2d(xv_,yv_,bins=[90,90],range=[[0,3.4],[-1.5,4.0]]); Hs2=gaussian_filter(Hc2,1.2)
im2=axDen.imshow(np.ma.masked_less(Hs2.T,0.3),origin="lower",extent=(0,3.4,-1.5,4.0),aspect="auto",cmap=cmap_,norm=LogNorm(vmin=0.3,vmax=Hs2.max()),interpolation="bilinear")
axDen.axvline(np.log10(5),color="#555555",lw=0.8,ls="--"); axDen.axhline(np.log10(5),color="#555555",lw=0.8,ls="--")
axDen.set_xticks([0,1,2,3]); axDen.set_xticklabels(["1","10","100","1000"]); axDen.set_yticks([-1,0,1,2,3,4]); axDen.set_yticklabels(["0.1","1","10","100","1000","10$^4$"])
axDen.set_xlabel("Longest allele ÷ 90th percentile",fontsize=8,labelpad=3); axDen.set_ylabel("Largest empty gap ÷ bulk spread",fontsize=8,labelpad=3); axDen.tick_params(labelsize=8,length=2); axDen.spines[["top","right"]].set_visible(False)
axDen.set_title("%s variable repeats"%format(int(vm.sum()),","),fontsize=8,loc="left",pad=4)
cx2=axDen.inset_axes([0.90,0.03,0.03,0.2]); cb2=fig.colorbar(im2,cax=cx2); cb2.set_ticks([1,10,100]); cb2.set_ticklabels(["1","10","100"]); cb2.ax.tick_params(labelsize=8,length=2); cb2.outline.set_visible(False); cb2.ax.minorticks_off(); cx2.set_title("repeats\nper bin",fontsize=8,loc="left",pad=3)
xx_all=fin.r_p90.values[vm]; yy_all=gg.gap_up.values[vm]; print("variable meeting x>=THRESH or gap>=THRESH:",int(((xx_all>=THRESH)|(yy_all>=THRESH)).sum()),"x>=10",int((xx_all>=THRESH).sum()),"gap>=10",int((yy_all>=THRESH).sum()),"union flag",int(yF[vm].sum()) if len(yF)==len(vm) else "na")
df=pd.DataFrame({"Screened":pS,"Variable":pV,"Outlier":pO}); cols=[SKY,BLUE,ORG]
keys3=[("Genomic element","Promoter + island"),("Genomic element","CpG island intersecting"),("Genomic element","Promoter")]; tk3=["Promoter + island","CpG island","Promoter"]

import pandas as pd, numpy as np, matplotlib.ticker as mt
from scipy.stats import fisher_exact as fe
AN=pd.read_csv('/home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/outputs/fig1/fig1_variable_locus_annotation.csv')
def can(m):
    comp=str.maketrans("ACGT","TGCA"); c=[]
    for q in (m,m[::-1].translate(comp)): c+= [q[i:]+q[:i] for i in range(len(q))]
    return min(c)
AN["can"]=[can(str(m)) for m in AN.motif]
AN["exon"]=AN.element.isin(["Coding exon","ncRNA exon"]); out=AN.outlier.values.astype(bool); NV=len(AN); NO=int(out.sum())
def stat(x):
    x=np.asarray(x,bool); a_=int((x&out).sum()); b_=NO-a_; c_=int((x&~out).sum()); d_=(NV-NO)-c_; _,p=fe([[a_,b_],[c_,d_]]); a2,b2,c2,d2=a_+.5,b_+.5,c_+.5,d_+.5; o=a2*d2/(b2*c2); se=np.sqrt(1/a2+1/b2+1/c2+1/d2)
    return dict(n_out=a_,pct_out=100*a_/NO,n_rest=c_,pct_rest=100*c_/(NV-NO),OR=o,lo=np.exp(np.log(o)-1.96*se),hi=np.exp(np.log(o)+1.96*se),p=p)
feats=[("Promoter (1 kb)",AN.element=="Promoter (1 kb)"),("5' UTR",AN.element=="5' UTR"),("Exon",AN.exon),("Intron",AN.element=="Intron"),("3' UTR",AN.element=="3' UTR"),("Intergenic",AN.element=="Intergenic"),("CpG island",AN.island_x),("Promoter + island",AN.island_x&AN.promoter_x)]
EF=pd.DataFrame([dict(feature=n,**stat(v)) for n,v in feats])
vc=AN.can.value_counts(); mots=[m for m,n in vc.items() if n>=0.01*NV]
MF=pd.DataFrame([dict(feature=m,**stat(AN.can==m)) for m in mots]).sort_values("OR",ascending=False).reset_index(drop=True)
EF.to_csv('/home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/outputs/fig1/'+"fig1_E_F_element_island_stats.csv",index=False); MF.to_csv('/home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/outputs/fig1/'+"fig1_G_H_motif_stats.csv",index=False); print(EF.round(3).to_string()); print(MF.round(3).to_string())
GREYC="#bdbdbd"; ORGC="#E69F00"
rc=GridSpecFromSubplotSpec(1,6,subplot_spec=rowg[1],width_ratios=[0.8,1.0,1.0,0.55,1.25,1.0],wspace=0.14)
def pair(axb,axo,D,y,hh=0.36):
    axb.barh(y+hh/2,D.pct_rest,height=hh,color=GREYC,lw=0); axb.barh(y-hh/2,D.pct_out,height=hh,color=ORGC,lw=0)
    axo.errorbar(D.OR,y,xerr=[D.OR-D.lo,D.hi-D.OR],fmt="o",ms=3.5,color="#333333",elinewidth=0.9)
    for yy,pp,hi_ in zip(y,D.p,D.hi):
        if pp<0.05: axo.text(hi_*1.15,yy,"*",fontsize=8,va="center",ha="left",fontweight="bold")
    axo.axvline(1,color="#777777",ls=":",lw=0.8); axo.set_xscale("log"); axo.minorticks_off(); axo.set_yticks(y); axo.set_yticklabels([])
    axo.set_xlabel("OR (95% CI)",fontsize=7); axo.xaxis.set_major_formatter(mt.ScalarFormatter()); axo.set_xticks([0.3,1,3])
    for q in (axb,axo): q.tick_params(labelsize=7,length=2); q.spines[["top","right"]].set_visible(False); q.set_ylim(y.min()-0.7,y.max()+0.7)
yE=np.arange(len(EF))[::-1].astype(float)
axE=fig.add_subplot(rc[1]); axF=fig.add_subplot(rc[2]); pair(axE,axF,EF,yE)
axE.set_yticks(yE); axE.set_yticklabels(EF.feature,fontsize=7); axE.set_xlabel("% of repeats",fontsize=7); axE.axhline(1.5,color="#999999",lw=0.5,xmax=1.0,clip_on=False)
yM=np.arange(len(MF))[::-1].astype(float)
g2=GridSpecFromSubplotSpec(1,2,subplot_spec=rc[4],width_ratios=[3,1.1],wspace=0.06); axG=fig.add_subplot(g2[0]); axG2=fig.add_subplot(g2[1],sharey=axG); axH=fig.add_subplot(rc[5])
for q in (axG,axG2): q.barh(yM+0.18,MF.pct_rest,height=0.36,color=GREYC,lw=0); q.barh(yM-0.18,MF.pct_out,height=0.36,color=ORGC,lw=0)
BR=(6.5,11.0); mx=max(MF.pct_rest.max(),MF.pct_out.max())+0.8; axG.set_xlim(0,BR[0]); axG2.set_xlim(BR[1],mx); axG.set_xticks([0,2,4,6]); axG2.set_xticks([int(np.ceil(BR[1]/2)*2),int(mx//2*2)])
axG.spines[["top","right"]].set_visible(False); axG2.spines[["top","left"]].set_visible(False); axG2.tick_params(labelleft=False,left=False,labelsize=7,length=2); axG.tick_params(labelsize=7,length=2)
dk=dict(marker=[(-1,-0.6),(1,0.6)],markersize=6,linestyle="none",color="k",mec="k",mew=0.8,clip_on=False); axG.plot([1],[0],transform=axG.transAxes,**dk); axG2.plot([0],[0],transform=axG2.transAxes,**dk)
axG.set_yticks(yM); axG.set_yticklabels(MF.feature,fontsize=7); axG.set_ylim(yM.min()-0.7,yM.max()+0.7); axG.set_xlabel("% of repeats",fontsize=7,x=0.75)
pair(axG,axH,MF,yM) if False else None
axH.errorbar(MF.OR,yM,xerr=[MF.OR-MF.lo,MF.hi-MF.OR],fmt="o",ms=3.5,color="#333333",elinewidth=0.9)
for yy,pp,hi_ in zip(yM,MF.p,MF.hi):
    if pp<0.05: axH.text(hi_*1.15,yy,"*",fontsize=8,va="center",ha="left",fontweight="bold")
axH.axvline(1,color="#777777",ls=":",lw=0.8); axH.set_xscale("log"); axH.minorticks_off(); axH.set_yticks(yM); axH.set_yticklabels([]); axH.set_ylim(yM.min()-0.7,yM.max()+0.7); axH.set_xlabel("OR (95% CI)",fontsize=7); axH.xaxis.set_major_formatter(mt.ScalarFormatter()); axH.set_xticks([0.3,1,3]); axH.tick_params(labelsize=7,length=2); axH.spines[["top","right"]].set_visible(False)
from matplotlib.patches import Patch
fig.legend(handles=[Patch(color=GREYC,label="Other variable repeats"),Patch(color=ORGC,label="Outlier repeats")],loc="lower right",ncol=2,fontsize=7,frameon=False,bbox_to_anchor=(0.985,0.0))
fig.canvas.draw()
for L_,ax_ in [("A",axA),("B",axCs[0]),("C",axD0),("D",axDen),("E",axE),("F",axF),("G",axG),("H",axH)]:
    bb=ax_.get_position(); dx=0.045 if L_ in "BCEG" else (0.005 if L_ in "AD" else 0.0); 
    fig.text(bb.x0-(0.058 if L_ in "EG" else (0.045 if L_ in "BC" else 0.012)),bb.y1+0.012,L_,fontsize=10,fontweight="bold",ha="left",va="bottom")
axDen.set_box_aspect(1)
# tables from this run
pd.DataFrame([("TRExplorer v2.0 catalog",5599658),("GC-rich repeats",139660),("Screened repeats",89753),("Variable repeats",N_VAR),("Outlier repeats",int(y.sum()))],columns=["set","n"]).to_csv(C+"tables/TableS1_locus_funnel.csv",index=False)
pd.DataFrame({k:res2[k] for k in ["Screened repeats","Variable repeats","Outlier repeats"]}).fillna(0).astype(int).to_csv(C+"tables/TableS2_locus_class_by_intersection.csv")
PAL.save(fig,FIG+"fig1_main_outlier_repeats.png",dpi=300,bbox_inches="tight"); print("saved fig1 main")
