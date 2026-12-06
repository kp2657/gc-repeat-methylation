
import os,sys,numpy as np,pandas as pd
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/')
sys.path.insert(0,HERE); from config import IN,OUT
src=open(HERE+'43_fig2_methylation_classes.py').read()
a=src.index("bed=[l.rstrip()"); b=src.index("ann=pd.read_csv"); exec(src[a:b])
a=src.index("ph="); b=src.index("def runlen"); H=os.path.expanduser('~'); exec(src[a:b])
from figlib import *
import matplotlib.pyplot as plt
j=11353; ln,mf,cc=alleles(j); m=~np.isnan(ln)&~np.isnan(mf); ln,mf,cc=ln[m],mf[m],cc[m]
lv=np.round(ln).astype(int); df=pd.DataFrame({'l':lv,'m':mf*cc,'c':cc,'n':1}).groupby('l').sum(); df=df[df.n>=15]; df['mm']=df.m/df.c
fig,ax=plt.subplots(figsize=(4.2,3))
ax.scatter(ln,mf,s=1.5,color='0.7',lw=0,alpha=0.3,rasterized=True)
ax.plot(df.index,df.mm,'o-',color='#7F6FB5',ms=3,lw=1)
ax.set_xlabel('Repeat units'); ax.set_ylabel('Methylation'); ax.set_title('idx 11353 chr6:177,371,048',fontsize=8)
PAL.save(fig,HERE+'outputs/figs/figS2_locus_11353.png',dpi=200)
print(len(df),'levels')
