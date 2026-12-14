"""425b: compose Fig 3 in the approved v19 layout (A flowchart, B examples, C volcano, D Venn, E-H gain bars+forests), gain-only 67 calls."""
import os
from PIL import Image,ImageChops,ImageDraw,ImageFont
FG=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/outputs/figs/")
def trim(im,m=10):
    im=im.convert("RGB");bb=ImageChops.difference(im,Image.new("RGB",im.size,(255,255,255))).getbbox();im=im.crop(bb) if bb else im
    out=Image.new("RGB",(im.width+2*m,im.height+2*m),(255,255,255));out.paste(im,(m,m));return out
def fit(im,w=None,h=None):
    if w: return im.resize((w,int(im.height*w/im.width)),Image.LANCZOS)
    return im.resize((int(im.width*h/im.height),h),Image.LANCZOS)
A=trim(Image.open(FG+"fig3t_A.png"));B=trim(Image.open(FG+"fig3s_B_final.png"));C=trim(Image.open(FG+"fig3r_C.png"));D=trim(Image.open(FG+"fig3r_D.png"));HK=trim(Image.open(FG+"fig3t_HKgain.png"))
W=2614
B=fit(B,int(W*0.74));A=fit(A,int(W*0.24))
row1=Image.new("RGB",(W,max(A.height,B.height)),(255,255,255));row1.paste(A,(0,0));row1.paste(B,(W-B.width,0))
C=fit(C,int(W*0.30));D=fit(D,int(W*0.26))
rh=max(C.height,D.height);row2=Image.new("RGB",(W,rh),(255,255,255));row2.paste(C,(int(W*0.27),0));row2.paste(D,(int(W*0.27)+C.width+int(W*0.06),0))
HK=fit(HK,W)
out=Image.new("RGB",(W,row1.height+row2.height+HK.height+80),(255,255,255))
y=0;pos={}
out.paste(row1,(0,y));pos["A"]=(10,y+5);pos["B"]=(W-B.width,y+5);y+=row1.height+40
out.paste(row2,(0,y));pos["C"]=(int(W*0.27),y+5);pos["D"]=(int(W*0.27)+C.width+int(W*0.06),y+5);y+=row2.height+40
out.paste(HK,(0,y))
try: f=ImageFont.truetype('/home/jupyter/.fonts/SourceSansPro-Bold.otf',66)
except Exception: f=ImageFont.load_default()
dr=ImageDraw.Draw(out)
for k,(x,yy) in pos.items(): dr.text((x,yy),k,fill=(0,0,0),font=f)
out.save(FG+"fig3t_final_draft_gain67_v19layout.png",dpi=(300,300));out.convert("RGB").save(FG+"fig3t_final_draft_gain67_v19layout.pdf",resolution=300);print(out.size)
