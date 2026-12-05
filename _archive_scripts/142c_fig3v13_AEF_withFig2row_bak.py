# 142a: Fig 3 v10 (extended calls) stage 1 -- panel A (funnel) and panels E/F (paired bars + OR by feature). Run: python 139a_fig3v13_AEF.py
import os,sys
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/')
sys.path.insert(0,HERE); from config import IN,OUT
from figlib import *
from matplotlib.patches import FancyBboxPatch
import numpy as np, pandas as pd, matplotlib
from scipy.stats import fisher_exact
C=OUT; CA=C+'cpg_all/'; FIG=C+'figs/'
plt.rcParams.update({'axes.spines.top':False,'axes.spines.right':False})
TEST='#F3D58E'; LD='#A65E00'; GR='#BDBDBD'
en=pd.read_csv(CA+'enrich141nd5k_all_INTERNAL.csv'); FIN=set(pd.read_csv(CA+'fig3_final_hits_INTERNAL.csv').idx); en['hit']=(en.bh<0.05)&en.idx.isin(FIN)
L=pd.read_csv(CA+'meth_outlier_loci_INTERNAL.csv')
n133=pd.read_csv(CA+'run141_all_calls_INTERNAL.csv',usecols=['idx']).idx.nunique()
n135=pd.read_csv(CA+'run141k_all_calls_INTERNAL.csv',usecols=['idx']).idx.nunique()
n137=pd.read_csv(CA+'run141_137k_all_calls_INTERNAL.csv',usecols=['idx']).idx.nunique()
stages=[(len(L),'Loci scanned'),(n133,'>=1 outlier call'),(n135,'>=1 call after\nreference filter'),(n137,'>=1 call after\nmode filter'),(len(en),'Testable for\nlength dependence'),(int((en.bh<0.05).sum()),'Length-dependent\n(BH<0.05)'),(int(en.hit.sum()),'Repeat-supported\n(SuSiE PIP>0.95)')]
print('FUNNEL',stages)
# idx -> annotation
bed=[l.rstrip().split(chr(9)) for l in open(IN+'trgt_v2/adv12034.trgt.bed')]
bc=np.array([b[0] for b in bed]); bs=np.array([int(b[1]) for b in bed])
ann=pd.read_csv(C+'fig1/screened_locus_features_gencode.csv')
key=pd.Series(range(len(ann)),index=pd.MultiIndex.from_arrays([ann.chrom,ann.start_0based]))
best=None
for off in [0,-1,1]:
    ix=np.array([key.get((c,p+off),-1) for c,p in zip(bc[en.idx.values],bs[en.idx.values])])
    if best is None or (ix>=0).sum()>(best[1]>=0).sum(): best=(off,ix)
ix=best[1]; ok=ix>=0; print('annotated',int(ok.sum()),'of',len(en),'offset',best[0])
E=en[ok].reset_index(drop=True); a2=ann.iloc[ix[ok]].reset_index(drop=True)
reg=a2.GencodeGeneRegion.fillna('intergenic').replace({'CDS':'Exon','exon':'Exon','promoter':'Promoter',"5' UTR":"5′ UTR","3' UTR":"3′ UTR",'intron':'Intron','intergenic':'Intergenic'}).values
isl=(pd.to_numeric(a2.cpgi_distance_bp,errors='coerce').fillna(1e9).values<=0); prom=(reg=='Promoter'); mot=a2.CanonicalMotif.fillna('').values
F={e:(reg==e) for e in ['Promoter',"5′ UTR",'Exon','Intron',"3′ UTR",'Intergenic']}
F['CpG island']=isl; F['Promoter + island']=prom&isl
hasat=np.array([any(c in 'AT' for c in m) for m in mot]); cpgm=np.array([('CG' in (m+m)) if m else False for m in mot])
F['Motif with A/T']=hasat&(mot!=''); F['Motif without A/T']=(~hasat)&(mot!=''); F['Motif with CpG']=cpgm; F['Motif without CpG']=(~cpgm)&(mot!='')
pr=pd.read_csv(C+'fig1/primary_step_graded.csv'); F['Primary locus (Fig 2)']=E.idx.isin(pr.idx).values
LOUT=os.environ.get('LENOUT_FILE','')
if LOUT: F['Length outlier (Fig 1)']=E.idx.isin(pd.read_csv(LOUT).idx).values
else: print('NOTE: Fig 1 length-outlier set not wired (set LENOUT_FILE)')
h=E.hit.values; t=~h
def fish(x):
    n1,n2,n3,n4=(h&x).sum()+.5,(h&~x).sum()+.5,(t&x).sum()+.5,(t&~x).sum()+.5
    o=n1*n4/(n2*n3); se=np.sqrt(1/n1+1/n2+1/n3+1/n4); p=fisher_exact([[(h&x).sum(),(h&~x).sum()],[(t&x).sum(),(t&~x).sum()]])[1]
    return o,o*np.exp(-1.96*se),o*np.exp(1.96*se),p
rows=[(k,100*(h&v).sum()/h.sum(),100*(t&v).sum()/t.sum())+fish(v) for k,v in F.items()]
cm=pd.Series(mot[h]).value_counts(); cm=cm[cm.index!='']; top=[k for k in cm.index if cm[k]>=5][:10]
for k in top: v=(mot==k); rows.append(('Motif '+k,100*(h&v).sum()/h.sum(),100*(t&v).sum()/t.sum())+fish(v))
T=pd.DataFrame(rows,columns=['name','pct_hit','pct_tested_nonhit','OR','lo','hi','p']); T.to_csv(C+'fig3v13_EF_table.csv',index=False); print(T.round(3).to_string())
fig=plt.figure(figsize=(7.6,6.2)); gs=fig.add_gridspec(1,3,width_ratios=[1.0,1.5,0.8],wspace=0.85,left=0.02,right=0.90,top=0.95,bottom=0.15)
ax=fig.add_subplot(gs[0]); ax.axis('off'); ax.set_xlim(0,1); ax.set_ylim(-0.05,1)
GREY='#7F7F7F'
def box(y,txt,n,col,w=0.62,hgt=0.105,x=0.0):
    ax.add_patch(FancyBboxPatch((x,y),w,hgt,boxstyle='round,pad=0.005,rounding_size=0.02',fc=col,ec='none'))
    ax.text(x+w/2,y+hgt*0.64,'{:,}'.format(n),ha='center',va='center',fontsize=7,fontweight='bold',color='w'); ax.text(x+w/2,y+hgt*0.27,txt,ha='center',va='center',fontsize=7,color='w')
def arrow(y1,y0,txt):
    ax.annotate('',xy=(0.31,y0),xytext=(0.31,y1),arrowprops=dict(arrowstyle='-|>',lw=0.7,color='0.3')); ax.text(0.36,(y1+y0)/2,txt,fontsize=7,va='center',color='0.2')
names=['Loci scanned','Outlier call(s)','Reference filter','Mode filter','Testable','Length-dependent','Repeat-supported']
filt=['>=5 consecutive CpGs,\n|shift| >= 0.3','per-call reference\nfilter (2.5/97.5%)','called state <= 5% of\nreference alleles','>=3 called persons,\nTRGT lengths available']
yb=[0.88,0.70,0.52,0.34,0.16]
for i in range(5): box(yb[i],names[i],stages[i][0],GREY)
box(-0.02,names[5],stages[5][0],LD)
for i in range(5): arrow(yb[i],yb[i+1]+0.105 if i<4 else -0.02+0.105,filt[i] if i<4 else 'BH < 0.05')
n=len(T); yy=np.arange(n)[::-1]
ax=fig.add_subplot(gs[1]); ax.barh(yy+.2,T.pct_hit,.38,color=LD,label=f'Repeat-supported loci (n={int(h.sum())})'); ax.barh(yy-.2,T.pct_tested_nonhit,.38,color=GR,label=f'Other tested loci (n={int(t.sum()):,})')
ax.set_yticks(yy); ax.set_yticklabels(T.name); ax.set_xlabel('% of loci',labelpad=2); ax.legend(frameon=False,fontsize=6.5,loc='upper center',bbox_to_anchor=(0.5,-0.11)); ax.set_ylim(-.8,n-.2); ax.set_title('Genomic feature and motif class')
axE=ax; ax=fig.add_subplot(gs[2],sharey=axE); ax.errorbar(T.OR,yy,xerr=[T.OR-T.lo,T.hi-T.OR],fmt='o',ms=3,color='k',lw=.8); ax.axvline(1,color='k',lw=.5,ls='--'); ax.set_xscale('log'); ax.set_yticks(yy); ax.tick_params(labelleft=False); ax.set_xlabel('Odds ratio (95% CI)'); ax.set_title('Enrichment')
for yv,p in zip(yy,T.p): ax.text(1.02,yv,('p=%.1e'%p),transform=ax.get_yaxis_transform(),fontsize=5.5,va='center')
fig.text(0.005,0.975,'A',fontsize=10,fontweight='bold');fig.text(0.34,0.975,'E',fontsize=10,fontweight='bold');fig.text(0.715,0.975,'F',fontsize=10,fontweight='bold')
PAL.save(fig,FIG+'fig3v13_stage1_AEF.png',dpi=300); print('saved')

fig=plt.gcf()
