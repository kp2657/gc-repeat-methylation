# 144: compose Fig 3 draft (A,E,F v10 extended calls; B v9 old calls; C v10; D placeholder). Run: python 144_fig3_compose_draft.py
import os
from PIL import Image,ImageDraw,ImageFont
F=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/outputs/figs/')
def trim(im,m=10):
    from PIL import ImageChops
    bg=Image.new(im.mode,im.size,(255,255,255)); b=ImageChops.difference(im,bg).getbbox()
    return im.crop((max(b[0]-m,0),max(b[1]-m,0),min(b[2]+m,im.width),min(b[3]+m,im.height))) if b else im
ld=lambda n: Image.open(F+n).convert('RGB')
aef=ld('fig3v10_stage1_AEF.png'); B=trim(ld('fig3v9_B.png')); C=trim(ld('fig3v10_C.png'))
A=trim(aef.crop((0,0,int(aef.width*0.30),aef.height))); EF=trim(aef.crop((int(aef.width*0.30),0,aef.width,aef.height)))
W=3600; pad=60; CUT=0.216
A=trim(aef.crop((0,0,int(aef.width*CUT),aef.height))); EF=trim(aef.crop((int(aef.width*(CUT+0.002)),0,aef.width,aef.height)))
def fit(im,w): return im.resize((w,int(im.height*w/im.width)),Image.LANCZOS)
fb=os.path.expanduser('~/.fonts/NimbusSans-Bold.otf'); f1=ImageFont.truetype(fb,70) if os.path.exists(fb) else ImageFont.load_default()
fr=os.path.expanduser('~/.fonts/NimbusSans-Regular.otf'); fnt=ImageFont.truetype(fr,56) if os.path.exists(fr) else f1
def letter(canvas,txt,xy): ImageDraw.Draw(canvas).text(xy,txt,fill=(0,0,0),font=f1)
wA=int(W*0.20); a=fit(A,wA); wR=W-wA-3*pad; b=fit(B,wR)
c=fit(C,int(wR*0.48)); d=Image.new('RGB',(wR-c.width-pad,c.height),(255,255,255)); dd=ImageDraw.Draw(d); dd.rectangle((0,0,d.width-1,d.height-1),outline=(190,190,190),width=4); dd.text((60,d.height//2-40),'D: length-bin plot (not built yet)',fill=(120,120,120),font=fnt)
ef=fit(EF,int(W*0.62))
hTop=max(a.height,b.height+pad+c.height); H=pad+hTop+pad+ef.height+pad
S=Image.new('RGB',(W,H),(255,255,255)); y=pad
S.paste(a,(pad,y)); xr=2*pad+wA
S.paste(b,(xr,y)); letter(S,'B',(xr-5,y-10)); y2=y+b.height+pad
S.paste(c,(xr,y2)); S.paste(d,(xr+c.width+pad,y2)); letter(S,'D',(xr+c.width+pad+10,y2))
S.paste(ef,((W-ef.width)//2,pad+hTop+pad))
S.save(F+'fig3_draft_composed.png',dpi=(300,300)); S.save(F+'fig3_draft_composed.pdf',resolution=300); print('saved',S.size)
