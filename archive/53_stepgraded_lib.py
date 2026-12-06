
import os,sys,numpy as np,pandas as pd
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/')
sys.path.insert(0,HERE); from config import IN,OUT
src=open(HERE+'43_fig2_methylation_classes.py').read()
a=src.index("bed=[l.rstrip()"); b=src.index("ann=pd.read_csv"); exec(src[a:b])
a=src.index("ph="); b=src.index("def runlen"); H=os.path.expanduser('~'); exec(src[a:b])
B=HERE+'outputs/fig1/'
def cutoff(ln):
    v=np.sort(np.round(ln).astype(int)); n=len(v)
    u,cnt=np.unique(v,return_counts=True)
    if len(u)<2: return None
    beyond=n-np.cumsum(cnt)       # alleles strictly above each distinct length
    gaps=np.diff(u); ok=(beyond[:-1]<=0.01*n)&(beyond[:-1]>0)
    if not ok.any(): return None
    gi=np.where(ok)[0][np.argmax(gaps[ok])]
    return float(u[gi+1]),float(gaps[gi])
