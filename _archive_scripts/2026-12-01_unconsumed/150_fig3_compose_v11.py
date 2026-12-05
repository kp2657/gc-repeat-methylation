# 150: compose Fig 3 v11: A funnel | B examples (old calls) / C density | D volcano | G Venn / E,F split features+motifs / H length-bin placeholder
import os,sys
sys.path.insert(0,os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/'))
from PIL import Image,ImageDraw,ImageFont,ImageChops
F=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/outputs/figs/')
def trim(im,m=10):
    bg=Image.new(im.mode,im.size,(255,255,255)); b=ImageChops.difference(im,bg).getbbox()
    return im.crop((max(b[0]-m,0),max(b[1]-m,0),min(b[2]+m,im.width),min(b[3]+m,im.height))) if b else im
ld=lambda n: trim(Image.open(F+n).convert('RGB'))
aef=Image.open(F+'fig3v10_stage1_AEF.png').convert('RGB'); CUT=0.216
A=trim(aef.crop((0,0,int(aef.width*CUT),aef.height)))
B=ld('fig3v12_B.png'); Cv=ld('fig3v11_C_volcano.png'); Dv=ld('fig3v12_D_methvolcano.png'); V=ld('fig3v12_venn_prop.png'); EF=ld('fig3v11_EF_split.png')
W=3600; pad=60
def fh(im,h): return im.resize((int(im.width*h/im.height),h),Image.LANCZOS)
def fw(im,w): return im.resize((w,int(im.height*w/im.width)),Image.LANCZOS)
from matplotlib import font_manager as fm
def FP(sz):
    for fam in ('Nimbus Sans','Arial','Helvetica','Liberation Sans','DejaVu Sans'):
        try: return ImageFont.truetype(fm.findfont(fm.FontProperties(family=fam,weight='bold'),fallback_to_default=False),sz)
        except Exception: pass
    return ImageFont.load_default()
fnt=FP(50)
def row(ims,H):
    ims=[fh(i,H) for i in ims]; tot=sum(i.width for i in ims); s=min(1,(W-pad*(len(ims)+1))/tot)
    ims=[i.resize((int(i.width*s),int(i.height*s)),Image.LANCZOS) for i in ims]
    h=max(i.height for i in ims); r=Image.new('RGB',(W,h+pad),'white'); x=pad
    xs=[]
    for i in ims: r.paste(i,(x,pad//2)); xs.append(x); x+=i.width+pad
    return r,xs
r1,_=row([A,B],1500)
r2,xs=row([Cv,Dv,V],1000)

r3=Image.new('RGB',(W,0),'white'); e=fw(EF,W-2*pad); r3=Image.new('RGB',(W,e.height+pad),'white'); r3.paste(e,(pad,pad//2))
import matplotlib; matplotlib.use('Agg')
from figlib import *
_f=plt.figure(figsize=(12,1.4),dpi=300); _f.text(0.005,0.8,'H',fontsize=10,fontweight='bold'); _f.text(0.03,0.78,'Length-bin plot (not built yet)',fontsize=8,color='#888888'); _f.savefig(F+'_ph.png',dpi=300); r4=Image.open(F+'_ph.png').convert('RGB'); r4=r4.resize((W,int(r4.height*W/r4.width)))
rows=[r1,r2,r3,r4]; out=Image.new('RGB',(W,sum(r.height for r in rows)),'white'); y=0
for r in rows: out.paste(r,(0,y)); y+=r.height
out.save(F+'fig3_v14_composed.png',dpi=(300,300)); out.save(F+'fig3_v14_composed.pdf',resolution=300); print('saved',out.size)
