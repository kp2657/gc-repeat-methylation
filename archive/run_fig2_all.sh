python -u 230a_fig2v4_A.py > ra.log 2>&1
python -u 238_fig2v5_DE.py > rde.log 2>&1
python -u 240_fig2v5_G2.py > 240.log 2>&1
python -u 230c_fig2v5_bottom.py > 230c.log 2>&1
python -c "from PIL import Image;im=Image.open('outputs/figs/fig2v5_bottom_raw.png');im.crop((0,700,im.width,im.height)).save('outputs/figs/fig2v5_HK.png')" > rcrop.log 2>&1
python -u 239_fig2v5_compose.py > rcomp.log 2>&1
echo ALLDONE > rall.log
