
import os,sys,glob
D=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");os.chdir(D);sys.path.insert(0,D)
from matplotlib import font_manager as fm
for f in glob.glob(D+"fonts/*.otf")+glob.glob(os.path.expanduser("~/.fonts/*.otf")):fm.fontManager.addfont(f)
import importlib,palette;importlib.reload(palette)
import pandas as pd,numpy as np,matplotlib,matplotlib.pyplot as plt
from PIL import Image,ImageDraw,ImageFont,ImageChops
from config import OUT
F=OUT+"figs/"
def trim(im):
    im=im.convert("RGB");b=ImageChops.difference(im,Image.new("RGB",im.size,"white")).getbbox();return im.crop(b) if b else im
W=2280;pad=70;A=trim(Image.open(F+"fig2v4_A.png"));RW=(W-A.width-pad)/300.0
print("A width",A.width,"RW in",round(RW,2))
COL={"afr":"#0072B2","eur":"#009E73","amr":"#CC79A7","eas":"#56B4E9","sas":"#555555"};G=list(COL)
d=pd.read_csv(OUT+"cpg_all/ancestry_paired_reg2768_INTERNAL.csv")
LD=set(pd.read_csv(OUT+"../outputs/run_2026-12-01/fig2_final_ld_INTERNAL.csv").idx) if False else set(pd.read_csv(D+"outputs/run_2026-12-01/fig2_final_ld_INTERNAL.csv").idx)
d["ld"]=d.idx.isin(LD);print("tested",len(d),"ld",int(d.ld.sum()),"indep",int((~d.ld).sum()))
fig=plt.figure(figsize=(RW,5.4));gs=fig.add_gridspec(2,1,height_ratios=[1.05,1.0],hspace=0.4)
sb=gs[0].subgridspec(2,3,hspace=0.6,wspace=0.2);bax=[]
for i,g in enumerate(G):
    a=fig.add_subplot(sb[i//3,i%3],sharex=bax[0] if bax else None,sharey=bax[0] if bax else None);bax.append(a)
    t=d[np.isfinite(d["beta_"+g])&(d["se_"+g]>0)];x=t["beta_"+g];z=(x/t["se_"+g]).abs().clip(lower=0.3);ld=t.ld
    a.scatter(x[~ld],z[~ld],s=1.5,color="#BBBBBB",alpha=.5,lw=0,rasterized=True);a.scatter(x[ld],z[ld],s=3,color=COL[g],alpha=.8,lw=0,rasterized=True)
    a.set_yscale("log");a.set_xlim(-.6,.6);a.set_title("%s (%s loci)"%(g.upper(),format(len(t),",")),loc="left",fontsize=8)
    for s in("top","right"):a.spines[s].set_visible(False)
    if i in(0,3):a.set_ylabel("|z|")
    else:a.tick_params(labelleft=False)
    if i>=2:a.set_xlabel("Change")
    else:a.tick_params(labelbottom=False)
c=fig.add_subplot(gs[1]);m=d[np.isfinite(d.beta_meta)&(d.se_meta>0)];z=(m.beta_meta/m.se_meta).abs().clip(lower=.3);ld=m.ld;pos=m.beta_meta>0
c.scatter(m.beta_meta[~ld],z[~ld],s=3,color="#BBBBBB",alpha=.5,lw=0,rasterized=True,label="Independent of length (%s)"%format(int((~ld).sum()),","))
c.scatter(m.beta_meta[ld&pos],z[ld&pos],s=5,color="#0072B2",lw=0,label="Length-dependent: longer = more methylated (%d)"%int((ld&pos).sum()))
c.scatter(m.beta_meta[ld&~pos],z[ld&~pos],s=5,color="#CC79A7",lw=0,label="Length-dependent: longer = less methylated (%d)"%int((ld&~pos).sum()))
c.set_yscale("log");c.set_xlabel("Methylation change (meta-analysis)");c.set_ylabel("Meta-analysis |z|");c.legend(frameon=False,loc="lower right",markerscale=1.5)
for s in("top","right"):c.spines[s].set_visible(False)
fig.savefig(F+"fig2v4_BC.png",dpi=300,bbox_inches="tight")
exec(compile(open("233_fig2v4_D_example.py").read(),"233","exec"))
A=trim(Image.open(F+"fig2v4_A.png"));W=2280;pad=70
B=trim(Image.open(F+"fig2v4_BC.png"));E=trim(Image.open(F+"fig2v4_D.png"));Bt=trim(Image.open(F+"fig2v4_bottom.png"))
print("sizes A",A.size,"BC",B.size,"D",E.size,"bottom",Bt.size)
rh=B.height+pad+E.height
top=Image.new("RGB",(W,max(rh,A.height)),"white");top.paste(A,(0,0));top.paste(B,(A.width+pad,0));top.paste(E,(A.width+pad,B.height+pad))
out=Image.new("RGB",(W,top.height+pad+Bt.height),"white");out.paste(top,(0,0));out.paste(Bt,(0,top.height+pad))
ft=ImageFont.truetype(D+"fonts/NimbusSans-Bold.otf",50);dr=ImageDraw.Draw(out)
for t,xy in [("A",(5,0)),("B",(A.width+pad,0)),("C",(A.width+pad,int(B.height*0.50))),("D",(A.width+pad,B.height+pad-55))]:dr.text(xy,t,fill="black",font=ft)
out.save(F+"fig2v4_draft.png",dpi=(300,300));print("composed",out.size)
