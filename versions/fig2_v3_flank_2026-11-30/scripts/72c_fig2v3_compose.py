from PIL import Image
import os
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/outputs/figs/')
top=Image.open(HERE+'fig2v3_top.png').convert('RGB'); W=top.size[0]
parts=[top]
for f in ('fig2v3_bottom.png','fig2v3_anc.png','fig2v3_conv.png'):
    im=Image.open(HERE+f).convert('RGB'); parts.append(im.resize((W,int(im.size[1]*W/im.size[0]))))
PAD=80; H=sum(p.size[1] for p in parts)+PAD*(len(parts)-1); out=Image.new('RGB',(W,H),'white'); y=0
for p in parts: out.paste(p,(0,y)); y+=p.size[1]+PAD
out.save(HERE+'fig2v3_final.png',dpi=(300,300)); out.save(HERE+'fig2v3_final.pdf',resolution=300); print('saved',out.size)
