import glob,os,atexit,matplotlib
from matplotlib import font_manager as fm
_D=os.path.dirname(os.path.abspath(__file__))+"/"
for f in glob.glob(_D+"fonts/*.otf"):fm.fontManager.addfont(f)
F="Nimbus Sans"
matplotlib.rcParams.update({"font.family":F,"font.sans-serif":[F],"mathtext.fontset":"custom","mathtext.rm":F,"mathtext.it":F+":italic","mathtext.bf":F+":bold","mathtext.default":"regular","font.size":8,"axes.labelsize":8,"axes.titlesize":8,"xtick.labelsize":7,"ytick.labelsize":7,"legend.fontsize":7})
from matplotlib.text import Text
if not hasattr(Text,"_draw_true"):
    Text._draw_true=Text.draw
    _c={"forced":0,"ok":0}
    def _draw(self,renderer):
        if self.get_fontname()!=F:
            self.set_fontfamily(F);_c["forced"]+=1
        else:_c["ok"]+=1
        return Text._draw_true(self,renderer)
    Text.draw=_draw
    atexit.register(lambda:print("FONTGUARD forced",_c["forced"],"already-Nimbus",_c["ok"],flush=True))
