# 121: Fig 3 v3, descriptive, methylation-first outliers (Fig 1 untouched). Inputs: cpg_all/meth_outlier_loci_INTERNAL.csv (script 120).
import os,sys
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/')+''
sys.path.insert(0,HERE); from config import IN,OUT,THRESH
import numpy as np, pandas as pd, matplotlib, matplotlib.ticker
from figlib import *
from matplotlib.gridspec import GridSpec
from matplotlib.patches import FancyBboxPatch,FancyArrowPatch
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.contingency_tables import StratifiedTable
C=OUT; FIG=OUT+'figs/'
CT='#F3D58E'; CH='#A65E00'
L=pd.read_csv(C+'cpg_all/meth_outlier_loci_INTERNAL.csv')
pl=pd.read_csv(C+'cpg_all/person_level_all_INTERNAL.csv'); pl=pl[pl['mode']=='outlier']
hits1=set(pl[pl.hit==True].idx.astype(int)); tested1=set(pl.idx.astype(int))
O=L[L.locus_outlier].copy()
def testable(nm): return (O['a_'+nm]+O['b_'+nm]>0)&(O['a_'+nm]+O['c_'+nm]>0)&(O['c_'+nm]+O['d_'+nm]>0)
for nm in ['any','up','dn']:
    O['q_'+nm]=np.nan; t=testable(nm); O.loc[t,'q_'+nm]=multipletests(O.loc[t,'p_'+nm].values,method='fdr_bh')[1]
O['call']=(O.q_any<0.05); O['call_up']=(O.q_up<0.05); O['call_dn']=(O.q_dn<0.05)
O['in_1kb_hit']=O.idx.isin(hits1); O['in_1kb_tested']=O.idx.isin(tested1)
O.to_csv(C+'fig1/meth_first_loci_calls_INTERNAL.csv',index=False)
ncall=int(O.call.sum()); sh=set(O[O.call].idx)&hits1; nt=set(O[O.call].idx)&tested1
print('loci',len(L),'mo haps',int(L.n_mup.sum()+L.n_mdn.sum()),'loci with mo',int(((L.n_mup+L.n_mdn)>0).sum()),'length-outlier loci',len(O),'testable any',int(testable('any').sum()),'calls',ncall,'up',int(O.call_up.sum()),'dn',int(O.call_dn.sum()),'shared 1kb hits',len(sh),'tested at 1kb',len(nt))
mh={}
for nm in ['any','up','dn']:
    ok=L[((L['a_'+nm]+L['b_'+nm])>0)&((L['a_'+nm]+L['c_'+nm])>0)&(L['d_'+nm]>0)]
    st=StratifiedTable([np.array([[r['a_'+nm],r['b_'+nm]],[r['c_'+nm],r['d_'+nm]]],float) for _,r in ok.iterrows()])
    lo,hi=st.oddsratio_pooled_confint(); mh[nm]=(float(st.oddsratio_pooled),float(lo),float(hi))
print('MH',mh)
fig=plt.figure(figsize=(11.0,5.0)); gs=GridSpec(2,3,figure=fig,width_ratios=[1.0,1.1,1.3],height_ratios=[1,1],left=0.03,right=0.985,bottom=0.10,top=0.95,wspace=0.42,hspace=0.62)
# A: funnel
axA=fig.add_subplot(gs[:,0]); axA.set_xlim(0,1); axA.set_ylim(0,1); axA.axis('off')
boxes=[(f"{len(L):,} loci",f"{int(L.n_hap.sum())/1e6:.0f} M valid haplotype-locus units",CT),
 (f"{int(L.n_mup.sum()+L.n_mdn.sum()):,} methylation-outlier haplotypes",f"|z| >= 5, |shift| >= 0.20 within ancestry; {int(((L.n_mup+L.n_mdn)>0).sum()):,} loci",CT),
 (f"{len(O):,} length-outlier loci (Fig 1)",f"{int(testable('any').sum()):,} testable (informative 2x2)",CT),
 (f"{ncall} loci",f"enriched for methylation outliers\n(BH 5%): {int(O.call_up.sum())} hyper, {int(O.call_dn.sum())} hypo",CH)]
hh=0.20; ys=[0.78,0.53,0.28,0.03]
for (a,b,c),y in zip(boxes,ys):
    axA.add_patch(FancyBboxPatch((0.03,y),0.94,hh,boxstyle='round,pad=0.01,rounding_size=0.02',fc=c,ec='none',alpha=0.9 if c==CT else 1.0))
    axA.text(0.5,y+hh*0.66,a,ha='center',va='center',fontsize=8,fontweight='bold',color='k' if c==CT else 'w')
    axA.text(0.5,y+hh*0.27,b,ha='center',va='center',fontsize=7,color='k' if c==CT else 'w',wrap=True)
for y0,y1 in zip(ys[:-1],ys[1:]): axA.add_patch(FancyArrowPatch((0.5,y0-0.005),(0.5,y1+hh+0.005),arrowstyle='-|>',mutation_scale=7,color='0.35',lw=0.8))
# B: forest
axB=fig.add_subplot(gs[0,1]); labs=[('Any','any'),('Hyper','up'),('Hypo','dn')]
for i,(lb,nm) in enumerate(labs):
    o,lo,hi=mh[nm]; y=2-i; col=CH if nm!='dn' else BLUE
    axB.plot([lo,hi],[y,y],color=col,lw=1.2); axB.plot([o],[y],'o',color=col,ms=4.5)
    axB.text(hi*1.04,y,f"{o:.1f}",va='center',fontsize=7)
axB.axvline(1,color='0.5',lw=0.6,ls='--'); axB.set_yticks([2,1,0]); axB.set_yticklabels([x[0] for x in labs],fontsize=8); axB.set_xscale('log'); axB.xaxis.set_minor_locator(matplotlib.ticker.NullLocator()); axB.set_xlim(0.9,9); axB.set_xticks([1,2,4,8]); axB.set_xticklabels(['1','2','4','8'],fontsize=8)
axB.set_xlabel('Odds ratio (Mantel-Haenszel)',fontsize=8); axB.set_title('Methylation outliers are length outliers',fontsize=8,loc='left'); axB.tick_params(length=2.5,width=0.5)
# C: per-locus volcano
axC=fig.add_subplot(gs[0,2]); T=O[testable('any')]; yv=-np.log10(T.q_any.clip(lower=1e-30)); xv=T.d_lout
nc=~T.call.values
axC.scatter(xv[nc],yv[nc],s=4,color=CT,lw=0,alpha=0.8)
cc=T.call.values; shd=cc&T.in_1kb_hit.values
axC.scatter(xv[cc&~shd],yv[cc&~shd],s=12,color=CH,lw=0); axC.scatter(xv[shd],yv[shd],s=14,color=CH,edgecolor='k',lw=0.7)
axC.axhline(-np.log10(0.05),color='0.6',lw=0.5,ls='--')
axC.set_xlabel('Mean shift of length-outlier haplotypes',fontsize=8); axC.set_ylabel('-log10 q',fontsize=8); axC.tick_params(labelsize=8,length=2.5,width=0.5)
axC.set_title(f"{len(T):,} testable length-outlier loci",fontsize=8,loc='left')
axC.legend(handles=[plt.Line2D([],[],marker='o',ls='',color=CH,ms=4),plt.Line2D([],[],marker='o',ls='',color=CH,mec='k',ms=4),plt.Line2D([],[],marker='o',ls='',color=CT,ms=4)],labels=['call','call, also 1 kb hit','not called'],fontsize=7,frameon=False,loc='upper left')
# D: overlap with the 1 kb outlier test
axD=fig.add_subplot(gs[1,1]); a1=len(sh); a2=len(nt-hits1); a3=ncall-len(nt); b1=len(sh); b2=len(hits1)-len(sh)
def sbar(y,parts,cols):
    x=0
    for v,c in zip(parts,cols): axD.barh(y,v,left=x,color=c,height=0.55,lw=0); (axD.text(x+v/2,y,str(v),ha='center',va='center',fontsize=7,color='w' if c==CH else 'k') if v>0 else None); x+=v
sbar(1,[a1,a2,a3],[CH,SKY,GRY]); sbar(0,[b1,b2],[CH,'#DDDDDD'])
axD.set_yticks([1,0]); axD.set_yticklabels([f"Methylation-first\n({ncall})",f"1 kb carrier test\n({len(hits1)})"],fontsize=8); axD.set_xlabel('Loci',fontsize=8); axD.tick_params(labelsize=8,length=2.5,width=0.5)
axD.legend(handles=[plt.Rectangle((0,0),1,1,fc=CH),plt.Rectangle((0,0),1,1,fc=SKY),plt.Rectangle((0,0),1,1,fc=GRY),plt.Rectangle((0,0),1,1,fc='#DDDDDD')],labels=['both','1 kb tested, not a hit','not tested at 1 kb','not called here'],fontsize=7,frameon=False,loc='upper center',bbox_to_anchor=(0.5,-0.33),ncol=2)
axD.set_title('Overlap with the 1 kb carrier test',fontsize=8,loc='left'); axD.set_xlim(0,max(ncall,len(hits1))*1.05)
# E: fraction of length-outlier haplotypes that are methylation outliers
axE=fig.add_subplot(gs[1,2]); O['frac']=(O.a_any/O.n_lout.replace(0,np.nan)).where(O.n_lout>=5)
g1=O[O.call].frac.dropna(); g2=O[(~O.call)&O.in_1kb_tested].frac.dropna(); g3=O[(~O.call)&(~O.in_1kb_tested)].frac.dropna(); rng=np.random.default_rng(3)
for i,(g,c,nm) in enumerate([(g1,CH,'Called'),(g2,BLUE,'1 kb tested,\nnot called'),(g3,GRY,'Other length-\noutlier loci')]):
    axE.scatter(i+rng.uniform(-0.2,0.2,len(g)),g,s=3 if i else 8,color=c,lw=0,alpha=0.7); axE.plot([i-0.3,i+0.3],[g.median()]*2,color='k',lw=1.0)
    axE.text(i,-0.07,f"n~{len(g)}".replace('~','='),ha='center',va='top',fontsize=7)
axE.set_xticks(range(3)); axE.set_xticklabels(['Called','1 kb tested,\nnot called','Other length-\noutlier loci'],fontsize=8); axE.tick_params(axis='x',pad=14,length=0)
axE.set_ylabel('Fraction of length-outlier\nhaplotypes that are\nmethylation outliers',fontsize=8); axE.tick_params(axis='y',labelsize=8,length=2.5,width=0.5); axE.set_ylim(-0.02,1.02)
axE.set_title('Per locus (>= 5 length-outlier haplotypes)',fontsize=8,loc='left')
for ax in [axB,axC,axD,axE]:
    for s in ['top','right']: ax.spines[s].set_visible(False)
align_letters(fig,[[('A',axA)],[('B',axB),('D',axD)],[('C',axC),('E',axE)]])
PAL.save(fig,FIG+'fig3v3_methfirst.png',dpi=300,bbox_inches='tight'); print('saved fig3v3')
