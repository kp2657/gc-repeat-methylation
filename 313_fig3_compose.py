"""313: compose full Fig 3 = stage-1 panels (A funnel, E/F enrichment; 311) above the example-locus panel (B; 312). Writes outputs/figs/fig3v15_composed.png/.pdf"""
import os
from PIL import Image,ImageDraw,ImageFont
H=os.path.dirname(os.path.abspath(__file__))+"/outputs/figs/"
def trim(im,m=10):
    bg=Image.new(im.mode,im.size,(255,255,255));from PIL import ImageChops
    b=ImageChops.difference(im,bg).getbbox();im=im.crop(b) if b else im
    o=Image.new("RGB",(im.width+2*m,im.height+2*m),"white");o.paste(im,(m,m));return o
top=trim(Image.open(H+"fig3v14_stage1_AEF.png").convert("RGB"));bot=trim(Image.open(H+"fig3v15_B.png").convert("RGB"))
W=max(top.width,bot.width);top=top.resize((W,int(top.height*W/top.width)),Image.LANCZOS);bot=bot.resize((W,int(bot.height*W/bot.width)),Image.LANCZOS)
cv=Image.new("RGB",(W,top.height+bot.height+40),"white");cv.paste(top,(0,0));cv.paste(bot,(0,top.height+40))
d=ImageDraw.Draw(cv)
try: f=ImageFont.truetype(os.path.expanduser("~/.fonts/NimbusSans-Bold.otf"),64)
except Exception:
    import matplotlib.font_manager as fm
    f=ImageFont.truetype(fm.findfont("DejaVu Sans:bold"),64)
d.text((20,top.height+60),"B",fill="black",font=f)
cv.save(H+"fig3v15_composed.png",dpi=(300,300));cv.save(H+"fig3v15_composed.pdf",resolution=300);print("composed",cv.size)
