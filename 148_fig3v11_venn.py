# 148: Venn of Fig1 outlier loci (4,435), Fig2 replicated (264), Fig3 length-dependent (180)
import os,sys,numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
sys.path.insert(0,os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/')) 
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/'); C=HERE+'outputs/'; CA=C+'cpg_all/'
import importlib.util
for cand in ('figlib','palette'):
    try: PAL=importlib.import_module(cand); break
    except Exception: pass
L=pd.read_csv(CA+'meth_outlier_loci_INTERNAL.csv'); M=pd.read_csv(C+'fig1/allele_anc_meta_cr2.csv'); en=pd.read_csv(CA+'enrich141_all_INTERNAL.csv')
S1=set(L.idx[L.locus_outlier]); S2=set(M.idx[(M.q0<0.05)&(M.eff_m.abs()>=0.025)&(M.agree)]); S3=set(en.idx[en.bh<0.05])
print(len(S1),len(S2),len(S3))
reg={'1':len(S1-S2-S3),'2':len(S2-S1-S3),'3':len(S3-S1-S2),'12':len((S1&S2)-S3),'13':len((S1&S3)-S2),'23':len((S2&S3)-S1),'123':len(S1&S2&S3)}
print(reg); pd.Series(reg).to_csv(C+'fig3v11_venn_counts.csv')
from scipy.stats import fisher_exact
U=set(L.idx); T3=set(en.idx); T2=set(M.idx)
def fe(A,B,Uu): a=len(A&B);b=len(A-B);c=len(B-A);d=len(Uu)-a-b-c; return fisher_exact([[a,b],[c,d]])
print('Fig3 vs Fig2 (in both testable)',fe(S3&T2,S2&T3,T3&T2)); print('Fig3 vs Fig1 (in Fig3 testable)',fe(S3,S1&T3,T3)); print('Fig2 vs Fig1 (in Fig2 testable)',fe(S2,S1&T2,T2))
SC,GC,PC='#0072B2','#E69F00','#009E73'
fig,ax=plt.subplots(figsize=(3.6,3.4)); ax.set_aspect('equal'); ax.axis('off')
cs=[((-0.55,0.35),1.15,SC),((0.55,0.35),0.8,GC),((0,-0.55),0.75,PC)]
for (xy,r,c) in cs: ax.add_patch(Circle(xy,r,fc=c,ec=c,alpha=0.25,lw=1))
f=lambda v:'{:,}'.format(v)
for (x,y,k) in ((-0.95,0.5,'1'),(0.85,0.55,'2'),(0,-0.95,'3'),(0.1,0.7,'12'),(-0.45,-0.35,'13'),(0.45,-0.2,'23'),(0.0,0.05,'123')): ax.text(x,y,f(reg[k]),ha='center',va='center',fontsize=7)
ax.text(-1.45,1.75,'Fig 1: methylation\noutlier loci (n=%s)'%f(len(S1)),color=SC,fontsize=7,ha='left'); ax.text(0.25,1.4,'Fig 2: replicated\n(n=%s)'%f(len(S2)),color=GC,fontsize=7,ha='left'); ax.text(0,-1.5,'Fig 3: length-dependent (n=%s)'%f(len(S3)),color=PC,fontsize=7,ha='center')
ax.set_xlim(-1.8,1.8); ax.set_ylim(-1.7,2.2)
try: PAL.save(fig,HERE+'outputs/figs/fig3v11_venn',dpi=300)
except Exception as e: print('PALfail',e); fig.savefig(HERE+'outputs/figs/fig3v11_venn.png',dpi=300,bbox_inches='tight'); fig.savefig(HERE+'outputs/figs/fig3v11_venn.pdf',bbox_inches='tight')
print('saved')
