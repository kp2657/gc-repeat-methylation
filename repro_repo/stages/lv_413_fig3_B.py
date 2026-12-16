"""388: Fig 3 panel B in the v19 layout for the current hap5 calls: per-CpG mean profile (rest band + group line), heatmaps (rest / group haplotypes), allele scatter. Writes outputs/figs/fig3s_B.png"""
import sys,os
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");os.chdir(HERE);sys.path.insert(0,HERE);import fontguard
sys.argv=["x","0","16"]
src=open("378_effect_hapgroup.py").read();src=src[:src.index("from scipy.stats import rankdata as _rd")];exec(src)
s406=open("406_denovo_best3.py").read();exec(s406[:s406.index("rng=np.random.default_rng(15)")])
import matplotlib.ticker;import matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt
CA="outputs/cpg_all/";FG="outputs/figs/"
plt.rcParams.update({"font.size":7,"axes.titlesize":7,"axes.labelsize":8,"xtick.labelsize":7,"ytick.labelsize":7,"legend.fontsize":7,"pdf.fonttype":42,"axes.spines.top":False,"axes.spines.right":False})
GN="#009E73";LS="#CC79A7"
CALLS=pd.read_csv(CA+"hap5_called_t4_INTERNAL.csv").drop_duplicates(["idx","dir"])
D=pd.read_csv(CA+"fig3_susie_rule57_merged_INTERNAL.csv");fin=D[D.final].copy();R=pd.read_csv(CA+"proto_lingo_INTERNAL.csv")
fl=fin[fin.dir=="loss"].merge(R[["idx","dir","nb","d"]],on=["idx","dir"]).sort_values("nb",ascending=False)
J=pd.read_csv(CA+"jadhav_route_M_check_INTERNAL.csv");J=J[J.idx.notna()];GENE=dict(zip(J.idx.astype(int),J.gene))
chrom=[l.split("\t")[0] for l in open("inputs/trgt_v2/adv12034.trgt.bed")];pos=[l.split("\t")[1] for l in open("inputs/trgt_v2/adv12034.trgt.bed")]
EX=[(int(i),"gain") for i in open(CA+"fig3_B_examples.txt").read().split()]
def stitch(v):
    v=np.array(v,float);m=np.isfinite(v)
    if 0<m.sum()<len(v):v[~m]=np.interp(np.where(~m)[0],np.where(m)[0],v[m])
    return v
def fillg(M):
    M=np.array(M,float)
    for r in range(M.shape[0]):
        v=M[r];m=np.isfinite(v)
        if 0<m.sum()<len(v):v[~m]=np.interp(np.where(~m)[0],np.where(m)[0],v[m])
        elif m.sum()==0:v[:]=0
    return M
fig=plt.figure(figsize=(7.2,5.2));gs0=fig.add_gridspec(1,4,left=0.07,right=0.99,top=0.95,bottom=0.09,wspace=0.32)
for k,(j,d) in enumerate(EX):
    up,hl,A,G,Ll,f=prep3(j);hl=np.asarray(hl,float);isC,isR=sets(hl);o=run(f,up,hl)
    reg=np.zeros(len(up),bool);reg[o["w"][0]:o["w"][1]+1]=True;hm=np.nanmean(f[:,reg],axis=1);ok=np.isfinite(hm)
    thrq=np.quantile(hm[isC&ok],o["q"]);top=isR&ok&(hm>thrq);thr=0;r=pd.Series(dict(k=int(top.sum())))
    print("CALL",j,o["rule"],o["q"],o["k"],round(o["exp"],2),"win",o["w"],flush=True)
    cov=np.isfinite(f).mean(1);col=GN if d=="gain" else LS
    Mt=f[top&(cov>0.3)];Mr=f[(~top)&(cov>0.3)]
    if len(Mt)<2:Mt=f[top&(cov>0.1)]
    rng=np.random.default_rng(1);ri=rng.choice(len(Mr),min(24,len(Mr)),replace=False);ti=rng.choice(len(Mt),min(9,len(Mt)),replace=False)
    gs=gs0[k].subgridspec(4,1,height_ratios=[1.1,0.067*len(ri),0.067*len(ti),1.5],hspace=0.42)
    name=GENE.get(j,"%s:%s"%(chrom[j],format(int(pos[j]),",")))
    a=fig.add_subplot(gs[0]);x=np.arange(len(up));a.fill_between(x,stitch(np.nanpercentile(Mr,25,0)),stitch(np.nanpercentile(Mr,75,0)),color="k",alpha=.12,lw=0);a.plot(x,stitch(np.nanmean(Mr,0)),color="k",lw=.7);a.plot(x,stitch(np.nanmean(Mt,0)),color=col,lw=.9)
    ri_=np.where(reg)[0];a.axvspan(ri_.min(),ri_.max(),color=col,alpha=.2,lw=0);a.axvline(np.argmax(up>=0),color="k",ls=":",lw=.6);a.set_ylim(0,1);a.set_xticks([]);a.set_title("%s %s"%(name,d),pad=2)
    if k==0:a.set_ylabel("mean methylation")
    for nm,Mm,ids,gsi in [("rest",Mr,ri,1),("group",Mt,ti,2)]:
        h=fig.add_subplot(gs[gsi]);h.imshow(fillg(Mm[ids]),aspect="auto",cmap="YlOrBr",vmin=0,vmax=1,interpolation="nearest");h.set_xticks([]);h.set_yticks([]);h.axvline(np.argmax(up>=0)-.5,color="k",ls=":",lw=.6)
        for s_ in h.spines.values():s_.set_visible(False)
        if k==0:h.set_ylabel(nm,labelpad=1)
    h.set_xlabel("%d CpGs plotted; %d in window"%(len(up),int(reg.sum())),labelpad=1)
    s=fig.add_subplot(gs[3]);hmv=hm[ok];hlv=hl[ok];tv=top[ok]
    p90=np.percentile(hlv[~tv],90);cm=(~tv)&(hlv<=p90);ref=hmv[cm];lo,hi=np.percentile(ref,[5,95]);w=hi-lo;gain=d=="gain";th=thrq
    gv=hmv[tv];gl=hlv[tv];st=(gv>th) if gain else (gv<th)
    s.scatter(hlv[cm],hmv[cm],s=2,c="#999999",alpha=.25,lw=0,rasterized=True);s.scatter(gl[~st],gv[~st],s=7,c=col,alpha=.4,lw=0);s.scatter(gl[st],gv[st],s=11,c=col,alpha=1,lw=.4,edgecolors="k")
    s.axhspan(lo,hi,color="#bbbbbb",alpha=.25,lw=0)
    if 0<th<1:s.axhline(th,color="k",lw=.5,ls="--")
    s.set_xscale("log");s.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter());s.set_ylim(-0.03,1.03);s.set_xlabel("haplotype length (units)")
    if k==0:s.set_ylabel("region methylation")
    print(name,d,"k",int(r.k),"group",int(top.sum()),"rest",int((~top).sum()),"CpGs",len(up),"region",int(reg.sum()))
fig.savefig(FG+"fig3lv_B_final.png",dpi=300,bbox_inches="tight",pad_inches=0.05);print("saved")
