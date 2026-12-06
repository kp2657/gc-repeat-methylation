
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

det=pd.read_csv(D+"outputs/cpg_all/reg170i_all_merged_INTERNAL.csv");R=D+"outputs/run_2026-12-01/"
ldf=pd.read_csv(R+"fig2_final_ld_INTERNAL.csv").set_index("idx").cls;cm=pd.read_csv(R+"cmp226_INTERNAL.csv")
det["cf"]=det.idx.map(ldf);cm["cf"]=cm.idx.map(ldf);det["called"]=det.called.astype(str).eq("True")
t=det[np.isfinite(det.betaA)&np.isfinite(det.betaB)].copy();t["x"]=(t.betaA+t.betaB)/2;t["y"]=-np.log10(np.maximum(t.pA,t.pB).clip(lower=1e-300)).clip(upper=40)
nrun=int(det.nlen.notna().sum())-len(t);print("no candidate run",nrun,"plotted",len(t))
CC={"graded":"#E69F00","step_off":"#0072B2","irregular":"#444444"}
fig=plt.figure(figsize=(RW,5.6));gs=fig.add_gridspec(2,1,hspace=0.45)
b=fig.add_subplot(gs[0]);nc=t[~t.called];cl=t[t.called&t.cf.isna()]
b.scatter(nc.x,nc.y,s=2,color="#D0D0D0",alpha=.6,lw=0,rasterized=True,label="Not called (%s)"%format(len(nc),","))
b.scatter(cl.x,cl.y,s=3,color="#8C8C8C",alpha=.6,lw=0,rasterized=True,label="Called, independent of length (%s)"%format(len(cl),","))
for k,lab in [("graded","Graded"),("step_off","Step-off"),("irregular","Irregular")]:
    q=t[t.called&(t.cf==k)];b.scatter(q.x,q.y,s=4,color=CC[k],lw=0,rasterized=True,label="Length-dependent: %s (%d)"%(lab,len(q)))
b.axvline(0.05,color="#555",lw=.6,ls=":");b.axvline(-0.05,color="#555",lw=.6,ls=":");b.axhline(-np.log10(0.05),color="#555",lw=.6,ls="--")
b.set_xlabel("Length-rank effect, mean of two halves (beta)");b.set_ylabel("-log10 P (weaker half)");b.legend(frameon=False,loc="upper center",bbox_to_anchor=(.5,-.25),ncol=2,markerscale=1.5,handletextpad=.2)
b.set_title("Detection gate (%s loci with a candidate run; %s with none)"%(format(len(t),","),format(nrun,",")),loc="left",fontsize=8)
for s_ in("top","right"):b.spines[s_].set_visible(False)
c=fig.add_subplot(gs[1]);u=cm[np.isfinite(cm.r2u)&np.isfinite(cm.snru)]
c.scatter(u[u.cf.isna()].r2u,u[u.cf.isna()].snru.clip(upper=30),s=3,color="#8C8C8C",alpha=.6,lw=0,rasterized=True,label="Independent of length")
for k,lab in [("graded","Graded"),("step_off","Step-off"),("irregular","Irregular")]:
    q=u[u.cf==k];c.scatter(q.r2u,q.snru.clip(upper=30),s=4,color=CC[k],lw=0,rasterized=True,label=lab)
c.axvline(0.5,color="#555",lw=.6,ls=":");c.axhline(3,color="#555",lw=.6,ls="--");c.set_xlabel("Shape fit R-squared");c.set_ylabel("Shape SNR")
c.set_title("Shape gate (%s called loci with a fit)"%format(len(u),","),loc="left",fontsize=8)
for s_ in("top","right"):c.spines[s_].set_visible(False)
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
