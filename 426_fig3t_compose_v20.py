"""426: Fig 3 v19 style, new row order: A flowchart + B volcano + C Venn | D examples full row | E-H. Letters drawn with matplotlib/fontguard so they match E-H."""
import os,sys
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");sys.path.insert(0,HERE)
import fontguard
import matplotlib;matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image,ImageChops
import numpy as np
FG=HERE+"outputs/figs/"
def trim(im,m=10):
    im=im.convert("RGB");bb=ImageChops.difference(im,Image.new("RGB",im.size,(255,255,255))).getbbox();im=im.crop(bb) if bb else im
    o=Image.new("RGB",(im.width+2*m,im.height+2*m),(255,255,255));o.paste(im,(m,m));return o
def fit(im,w=None,h=None):
    if w: return im.resize((w,int(im.height*w/im.width)),Image.LANCZOS)
    return im.resize((int(im.width*h/im.height),h),Image.LANCZOS)
def letter(ch,scale=1.0):
    fig=plt.figure(figsize=(0.4,0.4),dpi=300*scale);fig.text(0.5,0.5,ch,fontsize=10,fontweight="bold",ha="center",va="center")
    fig.canvas.draw();im=Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[:,:,:3]);plt.close(fig);return trim(im,2)
A=trim(Image.open(FG+"fig3t_A.png"));V=trim(Image.open(FG+"fig3r_C.png"));N=trim(Image.open(FG+"fig3r_D.png"));B=trim(Image.open(FG+"fig3s_B_final.png"));HK=trim(Image.open(FG+"fig3t_HKgain.png"))
W=2614;pad=60;m=40
inner=W-2*m
ims=[A,V,N];VF=0.62;asp=A.width/A.height+V.width/V.height+VF*N.width/N.height
h1=min(1000,int((inner-2*pad)/asp));row1=[fit(A,h=h1),fit(V,h=h1),fit(N,h=int(h1*VF))]
B=fit(B,w=inner);HKs=fit(HK,w=inner);hs=HKs.width/HK.width
rows=[row1,[B],[HKs]]
Hh=m+h1+pad+B.height+pad+HKs.height+m
cv=Image.new("RGB",(W,Hh),(255,255,255))
y=m;pos=[]
tot=sum(i.width for i in row1)+2*pad;x=m+(inner-tot)//2
for k,i in enumerate(row1):
    dy=(h1-i.height)//2 if k==2 else 0
    cv.paste(i,(x,y+dy));pos.append(("ABC"[k],x,y+dy));x+=i.width+pad
y+=h1+pad;cv.paste(B,(m,y));pos.append(("D",m,y));y+=B.height+pad;cv.paste(HKs,(m,y))
for ch,x,y in pos:
    L=letter(ch,hs);cv.paste(L,(x,y))
cv.save(FG+"fig3t_final_draft_gain67_v20order.png");cv.save(FG+"fig3t_final_draft_gain67_v20order.pdf",resolution=300)
print(cv.size,hs)
