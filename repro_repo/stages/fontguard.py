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


def check_pdf_fonts(*paths):
    """Raise if any saved PDF embeds a non-Nimbus font (run at end of a figure stage)."""
    import re
    for p in paths:
        b=open(p,"rb").read()
        names=set(re.findall(rb"/FontName\s*/(?:[A-Z]{6}\+)?([A-Za-z0-9\-]+)",b))
        bad=[n.decode() for n in names if not n.decode().startswith("NimbusSans")]
        if bad: raise RuntimeError("non-Nimbus fonts embedded in "+p+": "+str(bad))
        print("FONTCHECK ok",p,sorted(n.decode() for n in names))
