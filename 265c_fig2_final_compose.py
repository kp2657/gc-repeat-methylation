import sys,os;sys.path.insert(0,os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline"));import fontguard
from PIL import Image,ImageDraw,ImageFont,ImageChops
D=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");F=D+"outputs/figs/"
def trim(im):
    im=im.convert("RGB");b=ImageChops.difference(im,Image.new("RGB",im.size,"white")).getbbox();return im.crop(b) if b else im
def get(n):return trim(Image.open(F+n))
W=2280;pad=70;gap=50
A=get("fig2v6_A.png");B=get("fig2v6_E.png");C=get("fig2v6_D.png");fit=lambda im:im.resize((1060,int(im.height*1060/im.width)),Image.LANCZOS);Dd=fit(get("fig2v5_F.png"));Ee=fit(get("fig2v5_G.png"));HK=get("fig2v6_HK.png")
HK=HK.resize((W,int(HK.height*W/HK.width)),Image.LANCZOS)
h=900;P=[im.resize((int(im.width*h/im.height),h),Image.LANCZOS) for im in (A,B,C)]
tot=sum(p.width for p in P)+2*gap;f=min(1.0,(W-120)/tot)
P=[p.resize((int(p.width*f),int(p.height*f)),Image.LANCZOS) for p in P];h1=max(p.height for p in P)
fb=ImageFont.truetype(D+"fonts/NimbusSans-Bold.otf",50)
y2=h1+pad;y4=y2+max(Dd.height,Ee.height)+pad
out=Image.new("RGB",(W,y4+HK.height),"white");dr=ImageDraw.Draw(out)
x=60;lets=[]
for p,t in zip(P,"ABC"):
    out.paste(p,(x,0));lets.append((t,(x-55,0)));x+=p.width+int(gap*f)
out.paste(Dd,(80,y2));out.paste(Ee,(1190,y2));lets+=[("D",(5,y2-5)),("E",(1135,y2-5))]
out.paste(HK,(0,y4));dr.line([(0,y4-pad//2),(W,y4-pad//2)],fill="#BBBBBB",width=2)
for t,xy in lets:dr.text(xy,t,fill="black",font=fb)
out.save(F+"fig2_final_draft.png",dpi=(300,300));out.save(F+"fig2_final_draft.pdf",resolution=300);print("composed",out.size)
