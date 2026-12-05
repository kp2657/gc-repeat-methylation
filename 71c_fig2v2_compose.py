from PIL import Image
import os
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/outputs/figs/')
top=Image.open(HERE+'fig2v2_top.png').convert('RGB'); bot=Image.open(HERE+'fig2v2_bottom.png').convert('RGB'); W=top.size[0]
bot=bot.resize((W,int(bot.size[1]*W/bot.size[0])))
out=Image.new('RGB',(W,top.size[1]+bot.size[1]),'white'); out.paste(top,(0,0)); out.paste(bot,(0,top.size[1]))
out.save(HERE+'fig2v2_final.png',dpi=(300,300)); out.save(HERE+'fig2v2_final.pdf',resolution=300); print('saved',out.size)
