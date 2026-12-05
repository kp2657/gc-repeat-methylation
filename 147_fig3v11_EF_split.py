# 147: Fig 3 E/F split by dominant call direction (gain vs loss), paired bars + forest like Fig 2 F-I
# 142a: Fig 3 v10 (extended calls) stage 1 -- panel A (funnel) and panels E/F (paired bars + OR by feature). Run: python 139a_fig3v10_AEF.py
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
en=pd.read_csv(CA+'enrich141_all_INTERNAL.csv'); en['hit']=en.bh<0.05
L=pd.read_csv(CA+'meth_outlier_loci_INTERNAL.csv')
n133=pd.read_csv(CA+'run141_all_calls_INTERNAL.csv',usecols=['idx']).idx.nunique()
n135=pd.read_csv(CA+'run141k_all_calls_INTERNAL.csv',usecols=['idx']).idx.nunique()
n137=pd.read_csv(CA+'run141_137k_all_calls_INTERNAL.csv',usecols=['idx']).idx.nunique()
stages=[(len(L),'Loci scanned'),(n133,'>=1 outlier call'),(n135,'>=1 call after\nreference filter'),(n137,'>=1 call after\nmode filter'),(len(en),'Testable for\nlength dependence'),(int(en.hit.sum()),'Length-dependent\n(BH<0.05)')]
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
T=pd.DataFrame(rows,columns=['name','pct_hit','pct_tested_nonhit','OR','lo','hi','p']); T.to_csv(C+'fig3v10_EF_table.csv',index=False); print(T.round(3).to_string())
F['Outlier repeat (Fig 1)']=E.idx.isin(set(L.idx[L.locus_outlier])).values
cd=pd.read_csv(CA+'run141_137k_all_calls_INTERNAL.csv',usecols=['idx','dir'])
gf=cd.groupby('idx').dir.agg(lambda s:(s=='gain').mean())
gv=E.idx.map(gf).fillna(0).values
g1=h&(gv>=0.5); g2=h&(gv<0.5); print('gain-dominant',g1.sum(),'loss-dominant',g2.sum(),'testable non-hit',t.sum(),flush=True)
def tabg(g):
    r=[]
    for k,v in list(F.items())+[('Motif '+m,(mot==m)) for m in top]:
        n=g.sum(); a=(g&v).sum(); b=(t&v).sum(); n1,n2,n3,n4=a+.5,n-a+.5,b+.5,t.sum()-b+.5
        o=n1*n4/(n2*n3); se=np.sqrt(1/n1+1/n2+1/n3+1/n4); pv=fisher_exact([[a,n-a],[b,t.sum()-b]])[1]; r.append((k,100*a/n,100*b/t.sum(),o,o*np.exp(-1.96*se),o*np.exp(1.96*se),pv))
    return pd.DataFrame(r,columns=['name','pa','pb','OR','lo','hi','p'])
T1=tabg(g1); T2=tabg(g2); T1.to_csv(C+'fig3v11_EF_gain.csv',index=False); T2.to_csv(C+'fig3v11_EF_loss.csv',index=False)
print(T1.round(2).to_string(),flush=True); print(T2.round(2).to_string(),flush=True)
SC,GC,BG='#0072B2','#E69F00','#B3B3B3'
fig=plt.figure(figsize=(8.6,4.6)); gsp=fig.add_gridspec(1,4,width_ratios=[1.1,0.8,1.1,0.8],wspace=0.62,left=0.12,right=0.97,top=0.92,bottom=0.2)
def panel(axb,axf,mask,title,letter):
    a1=T1[mask(T1.name)].reset_index(drop=True); a2=T2[mask(T2.name)].reset_index(drop=True); y=np.arange(len(a1))[::-1]
    axb.barh(y+0.25,a1.pa,0.23,color=SC); axb.barh(y,a2.pa,0.23,color=GC); axb.barh(y-0.25,a1.pb,0.23,color=BG)
    axb.set_yticks(y); axb.set_yticklabels([n.replace('Motif ','') for n in a1.name],fontsize=7); axb.set_xlabel('% of loci',fontsize=7); axb.tick_params(labelsize=7); axb.set_title(title,fontsize=8,loc='left')
    for d,col,off in ((a1,SC,.25),(a2,GC,0)):
        axf.errorbar(d.OR,y+off,xerr=[d.OR-d.lo,d.hi-d.OR],fmt='o',color=col,ms=3,lw=0.8)
        for yi,hi_,pv in zip(y+off,d.hi,d.p):
            st='***' if pv<0.001 else '**' if pv<0.01 else '*' if pv<0.05 else ''
            if st: axf.text(hi_*1.12,yi-0.06,st,color=col,fontsize=7,va='center',ha='left',fontweight='bold')
    axf.axvline(1,color='k',lw=0.6,ls=':'); axf.set_xscale('log'); axf.set_xlim(0.03,60); axf.set_yticks([]); axf.set_ylim(axb.get_ylim()); axf.set_xlabel('OR vs testable (95% CI)',fontsize=7); axf.tick_params(labelsize=7)
    axb.text(-0.62,1.04,letter,transform=axb.transAxes,fontsize=10,fontweight='bold')
ax=[fig.add_subplot(gsp[i]) for i in range(4)]
panel(ax[0],ax[1],lambda s:~s.str.startswith('Motif '),'Genomic feature','E'); panel(ax[2],ax[3],lambda s:s.str.startswith('Motif '),'Canonical motif','F')
from matplotlib.patches import Patch
fig.legend(handles=[Patch(color=SC,label='Gain-dominant (n=%d)'%g1.sum()),Patch(color=GC,label='Loss-dominant (n=%d)'%g2.sum()),Patch(color=BG,label='Testable, not length-dependent (n=%d)'%t.sum())],loc='lower center',ncol=3,frameon=False,fontsize=7); fig.text(0.99,0.075,'* P<0.05, ** P<0.01, *** P<0.001 (Fisher, vs testable)',ha='right',fontsize=6.5,color='#555555')
PAL.save(fig,HERE+'outputs/figs/fig3v11_EF_split',dpi=300); print('saved',flush=True)
