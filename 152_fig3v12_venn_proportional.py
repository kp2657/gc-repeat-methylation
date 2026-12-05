# 152: area-proportional 3-set Venn (matplotlib_venn) for Fig 1 outliers / Fig 2 replicated / Fig 3 length-dependent
import os,sys,numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib_venn import venn3,venn3_circles
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/'); sys.path.insert(0,HERE); C=HERE+'outputs/'; CA=C+'cpg_all/'
from figlib import *
L=pd.read_csv(CA+'meth_outlier_loci_INTERNAL.csv'); M=pd.read_csv(C+'fig1/allele_anc_meta_cr2.csv'); en=pd.read_csv(CA+'enrich141_all_INTERNAL.csv')
S1=set(L.idx[L.locus_outlier]); S2=set(M.idx[(M.q0<0.05)&(M.eff_m.abs()>=0.025)&(M.agree)]); S3=set(en.idx[en.bh<0.05])
SC,GC,PC='#0072B2','#E69F00','#009E73'
fig,ax=plt.subplots(figsize=(3.8,3.6))
v=venn3([S1,S2,S3],set_labels=('','',''),set_colors=(SC,GC,PC),alpha=0.3,ax=ax)
venn3_circles([S1,S2,S3],linewidth=0.6,color='0.35',ax=ax)
for k in ('100','010','001','110','101','011','111'):
    t=v.get_label_by_id(k)
    if t is not None: t.set_fontsize(7)
ax.annotate('Fig 1: outlier repeats\n(n=%s)'%format(len(S1),','),xy=(0.14,0.99),xycoords='axes fraction',ha='left',va='top',fontsize=7,color=SC,fontweight='bold')
ax.annotate('Fig 2: methylation-sensitive\nrepeats (n=%d)'%len(S2),xy=(0.98,0.97),xycoords='axes fraction',ha='right',va='top',fontsize=7,color=GC,fontweight='bold')
ax.annotate('Fig 3: outlier methylation,\nlength-dependent (n=%d)'%len(S3),xy=(0.5,0.07),xycoords='axes fraction',ha='center',va='bottom',fontsize=7,color=PC,fontweight='bold')
ax.text(-0.02,1.02,'G',transform=ax.transAxes,fontsize=10,fontweight='bold')
PAL.save(fig,C+'figs/fig3v12_venn_prop',dpi=300); print('saved')
