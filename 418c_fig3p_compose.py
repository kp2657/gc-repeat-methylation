
import os,glob
from PIL import Image,ImageDraw,ImageFont,ImageChops
P=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");F=P+"outputs/figs/"
def load(n):
    im=Image.open(F+n).convert("RGB");bg=Image.new("RGB",im.size,(255,255,255));bb=ImageChops.difference(im,bg).getbbox()
    im=im.crop((max(0,bb[0]-24),max(0,bb[1]-24),min(im.width,bb[2]+24),min(im.height,bb[3]+24)));return im
fs=glob.glob(P+"fonts/*Bold*")+glob.glob(P+"fonts/*bold*")
fnt=ImageFont.truetype(fs[0],70) if fs else ImageFont.load_default()
A,B,C,D,E=[load(n) for n in ["fig3p_A.png","fig3s_B_final.png","fig3p_C.png","fig3p_D.png","fig3p_E.png"]]
W=2400;pad=50
def fit(im,h):return im.resize((int(im.width*h/im.height),h),Image.LANCZOS)
rows=[]
def row(ims,h):
    ims=[fit(i,h) for i in ims];tot=sum(i.width for i in ims)+pad*(len(ims)-1)
    if tot>W:
        s=W/tot;ims=[i.resize((int(i.width*s),int(i.height*s)),Image.LANCZOS) for i in ims]
    return ims
r1=row([A,C],760);Bw=B.resize((W,int(B.height*W/B.width)),Image.LANCZOS);r3=row([D,E],720)
H=sum(max(i.height for i in r) for r in (r1,r3))+Bw.height+pad*4
can=Image.new("RGB",(W+pad*2,H),(255,255,255));dr=ImageDraw.Draw(can);y=pad
def place(r,letters,y):
    x=pad
    for im,l in zip(r,letters):
        can.paste(im,(x,y));dr.text((x,y),l,fill=(0,0,0),font=fnt);x+=im.width+pad
    return y+max(i.height for i in r)+pad
y=place(r1,"AC",y);can.paste(Bw,(pad,y));dr.text((pad,y),"B",fill=(0,0,0),font=fnt);y+=Bw.height+pad
y=place(r3,"DE",y)
can.save(F+"fig3p_final_draft_gain87.png");print(can.size)
