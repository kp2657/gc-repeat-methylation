import sys,os;sys.path.insert(0,os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline'));import fontguard
from PIL import Image,ImageDraw,ImageFont,ImageChops
D=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");F=D+"outputs/figs/"
def trim(im):
    im=im.convert("RGB");b=ImageChops.difference(im,Image.new("RGB",im.size,"white")).getbbox();return im.crop(b) if b else im
def get(n,size=(1359,700)):
    p=F+n
    return trim(Image.open(p)) if os.path.exists(p) else Image.new("RGB",size,"#F4F4F4")
W=2280;pad=70
A=get("fig2v6_A.png");B=get("fig2v6_B.png");C=get("fig2v6_C.png");Dd=get("fig2v6_D.png",(1110,900));E=get("fig2v6_E.png",(1110,900));Fp=get("fig2v6_F.png",(1110,900));Gp=get("fig2v6_G.png",(1110,900));HK=get("fig2v6_HK.png",(2280,860))
fb=ImageFont.truetype(D+"fonts/NimbusSans-Bold.otf",50);fh=ImageFont.truetype(D+"fonts/NimbusSans-Bold.otf",34)
HK=HK.resize((W,int(HK.height*W/HK.width)),Image.LANCZOS)
rx=A.width+pad+60
top_h=max(A.height,B.height+pad+C.height)
y2=top_h+pad+60;r2h=max(Dd.height,E.height);y3=y2+r2h+pad;r3h=max(Fp.height,Gp.height);y4=y3+r3h+pad
out=Image.new("RGB",(W,y4+HK.height),"white");dr=ImageDraw.Draw(out)
out.paste(A,(60,0));out.paste(B,(rx,0));out.paste(C,(rx,B.height+pad))
dr.line([(0,top_h+pad//2),(W,top_h+pad//2)],fill="#BBBBBB",width=2);dr.text((0,top_h+pad//2+10),"Ancestry replication of the length effect",fill="black",font=fh)
out.paste(Dd,(60,y2));out.paste(E,(1170,y2));out.paste(Fp,(60,y3));out.paste(Gp,(1170,y3));out.paste(HK,(0,y4))
for t,xy in [("A",(5,0)),("B",(rx,0)),("C",(rx,B.height+pad)),("D",(0,y2-5)),("E",(1170,y2-5)),("F",(0,y3-5)),("G",(1170,y3-5))]:dr.text(xy,t,fill="black",font=fb)
out.save(F+"fig2v6_draft.png",dpi=(300,300));out.save(F+"fig2v6_draft.pdf",resolution=300)
print("composed",out.size,"B/C present",os.path.exists(F+"fig2v6_B.png"),os.path.exists(F+"fig2v6_C.png"))
