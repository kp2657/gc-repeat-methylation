# Shared figure helpers: palette, aligned panel letters.
import os,sys,numpy as np
H=os.path.expanduser("~"); sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))

import glob
from matplotlib import font_manager as _fm
[_fm.fontManager.addfont(_f) for _f in glob.glob(os.path.dirname(os.path.abspath(__file__))+"/fonts/*.otf")+glob.glob(H+"/.fonts/*.otf")]
import palette as PAL; import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"mathtext.fontset":"custom","mathtext.it":"Nimbus Sans:italic","mathtext.rm":"Nimbus Sans","mathtext.default":"regular"})
BLUE,ORG,GRN,GRY,SKY="#0072B2","#E69F00","#009E73","#B3B3B3","#56B4E9"; FS=7
def align_letters(fig,groups):
    """groups: list of (list of (letter,ax)). Letters of one group share x (min tight x0 of the group's axes), y = top of own axes."""
    fig.canvas.draw(); rend=fig.canvas.get_renderer(); inv=fig.transFigure.inverted()
    def bb(a):
        b=a.get_tightbbox(rend) if a.axison else a.get_window_extent(rend); return inv.transform([[b.x0,b.y0],[b.x1,b.y1]])
    for grp in groups:
        x0=min(bb(a)[0][0] for _,a in grp)
        for t,a in grp: fig.text(x0-0.010,bb(a)[1][1]+0.004,t,fontsize=10,fontweight="bold",ha="left",va="bottom")
