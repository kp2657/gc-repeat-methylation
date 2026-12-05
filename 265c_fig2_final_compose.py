import sys,os;sys.path.insert(0,os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline"));import fontguard
from PIL import Image,ImageDraw,ImageFont,ImageChops
D=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");F=D+"outputs/figs/"
def trim(im):
    im=im.convert("RGB");b=ImageChops.difference(im,Image.new("RGB",im.size,"white")).getbbox();return im.crop(b) if b else im
def get(n):return trim(Image.open(F+n))
W=2280;pad=70
A=get("fig2v6_A.png");E=get("fig2v6_E.png").resize((1110,900));Dd=get("fig2v6_D.png").resize((1110,900));Fp=get("fig2v5_F.png").resize((1110,900));Gp=get("fig2v5_G.png").resize((1110,900));HK=get("fig2v6_HK.png")
HK=HK.resize((W,int(HK.height*W/HK.width)),Image.LANCZOS)
fb=ImageFont.truetype(D+"fonts/NimbusSans-Bold.otf",50);fh=ImageFont.truetype(D+"fonts/NimbusSans-Bold.otf",34)
rx=A.width+pad+60;r1=max(A.height,E.height);y2=r1+pad+60;y3=y2+900+pad;y4=y3+900+pad
out=Image.new("RGB",(W,y4+HK.height),"white");dr=ImageDraw.Draw(out)
out.paste(A,(60,0));out.paste(E,(rx,0));out.paste(Dd,(60,y2));out.paste(Fp,(1170,y2));out.paste(Gp,((W-1110)//2,y3));out.paste(HK,(0,y4))
dr.line([(0,y4-pad//2),(W,y4-pad//2)],fill="#BBBBBB",width=2)
for t,xy in [("A",(5,0)),("B",(rx,0)),("C",(0,y2-5)),("D",(1170,y2-5)),("E",((W-1110)//2-60,y3-5))]:dr.text(xy,t,fill="black",font=fb)
out.save(F+"fig2_final_draft.png",dpi=(300,300));out.save(F+"fig2_final_draft.pdf",resolution=300);print("composed",out.size)
