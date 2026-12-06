# 123: Fig 3 v5. Methylation outliers on their own; B-F use the Fig 1 J-M format (paired bars + odds ratios); G = enrichment for length outliers (haplotype level). Fig 1 untouched.
import os,sys
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/')+''
sys.path.insert(0,HERE); from config import IN,OUT,THRESH
import numpy as np, pandas as pd, matplotlib, matplotlib.ticker
from figlib import *
from matplotlib.gridspec import GridSpec,GridSpecFromSubplotSpec
from matplotlib.patches import FancyBboxPatch,FancyArrowPatch
from scipy.stats import fisher_exact
from statsmodels.stats.contingency_tables import StratifiedTable
C=OUT; FIG=OUT+'figs/'
CT='#F3D58E'; CH='#A65E00'; CD=BLUE
RATE=float(os.environ.get('RATE','0.001'))
L=pd.read_csv(C+'cpg_all/meth_outlier_loci_INTERNAL.csv'); Hh=pd.read_csv(C+'cpg_all/meth_outlier_haps_INTERNAL.csv')
L['nout']=L.n_mup+L.n_mdn; L['rate']=L.nout/L.n_hap; L['mo_locus']=L.rate>=RATE
up=Hh[Hh.delta>0]; dn=Hh[Hh.delta<0]
print('genome-wide rate',len(Hh)/L.n_hap.sum(),'mo loci',int(L.mo_locus.sum()),'of',len(L),'hyper-dominant',int((L.mo_locus&(L.n_mup>L.n_mdn)).sum()))
# locus annotation (as in 77): idx -> bed row -> (chrom,start) -> screened features
bed=[l.rstrip().split(chr(9)) for l in open(IN+"trgt_v2/adv12034.trgt.bed")]
bc=np.array([b[0] for b in bed]); bs=np.array([int(b[1]) for b in bed])
ann=pd.read_csv(C+'fig1/screened_locus_features_gencode.csv')
chrom=bc[L.idx.values]; pos=bs[L.idx.values]; best=None
key=pd.Series(range(len(ann)),index=pd.MultiIndex.from_arrays([ann.chrom,ann.start_0based]))
for off in [0,-1,1]:
    ix=np.array([key.get((c,p+off),-1) for c,p in zip(chrom,pos)])
    if best is None or (ix>=0).sum()>(best[1]>=0).sum(): best=(off,ix)
off,ix=best; ok=ix>=0; print('annotation matched',int(ok.sum()),'of',len(L),'offset',off)
Lm=L[ok].reset_index(drop=True); a2=ann.iloc[ix[ok]].reset_index(drop=True)
reg=a2.GencodeGeneRegion.fillna('intergenic').replace({'CDS':'Exon','exon':'Exon','promoter':'Promoter',"5' UTR":"5′ UTR","3' UTR":"3′ UTR",'intron':'Intron','intergenic':'Intergenic'}).values
isl=(pd.to_numeric(a2.cpgi_distance_bp,errors='coerce').fillna(1e9).values<=0); prom=(reg=='Promoter'); mot=a2.CanonicalMotif.fillna('').values
ELEM=['Promoter',"5′ UTR",'Exon','Intron',"3′ UTR",'Intergenic']
feats={e:(reg==e) for e in ELEM}; feats['CpG island']=isl; feats['Promoter + island']=prom&isl; cpgm=np.array([('CG' in (m+m)) if m else False for m in mot]); feats['Motif with CpG']=cpgm; feats['Motif without CpG']=(~cpgm)&(mot!=''); hasat=np.array([any(ch in 'AT' for ch in m) for m in mot]); feats['Motif with A/T']=hasat&(mot!=''); feats['Motif without A/T']=(~hasat)&(mot!=''); FN=list(feats); print('motif A/T frac',hasat.mean().round(3)); print('motif CpG frac',cpgm.mean().round(3))
A=Lm.mo_locus.values; B=~A; print('group sizes',int(A.sum()),int(B.sum()))
def fish(a,b,x):
    n1=(a&x).sum()+0.5;n2=(a&~x).sum()+0.5;n3=(b&x).sum()+0.5;n4=(b&~x).sum()+0.5
    o=n1*n4/(n2*n3); se=np.sqrt(1/n1+1/n2+1/n3+1/n4)
    p=fisher_exact([[(a&x).sum(),(a&~x).sum()],[(b&x).sum(),(b&~x).sum()]])[1]
    return o,o*np.exp(-1.96*se),o*np.exp(1.96*se),p
def tab(a,b,names,masks):
    r=[]
    for n,x in zip(names,masks):
        o,l,h,p=fish(a,b,x); r.append((n,100*(a&x).sum()/a.sum(),100*(b&x).sum()/b.sum(),o,l,h,p))
    return pd.DataFrame(r,columns=['name','pa','pb','OR','lo','hi','p'])
def motifs(a,b,thr=1.0):
    c=pd.Series(mot[a]).value_counts()/a.sum()*100; c2=pd.Series(mot[b]).value_counts()/b.sum()*100
    keep=[k for k in set(c.index)|set(c2.index) if k and (c.get(k,0)>=thr or c2.get(k,0)>=thr)]
    keep=sorted(keep,key=lambda k:-max(c.get(k,0),c2.get(k,0)))[:14]
    return keep,[mot==k for k in keep]
def bars(ax,df,ca,cb,cut=None,xmax=None,xl='% of loci'):
    n=len(df); yy=np.arange(n)[::-1]
    tr=(lambda v:v) if cut is None else (lambda v:np.where(v<=cut,v,cut+(v-cut)*0.18))
    ax.barh(yy+0.19,tr(df.pa.values),0.36,color=ca,lw=0); ax.barh(yy-0.19,tr(df.pb.values),0.36,color=cb,lw=0)
    ax.set_yticks(yy); ax.set_yticklabels(df.name,fontsize=8); ax.tick_params(length=2,width=0.5)
    if cut is not None:
        mx=max(df.pa.max(),df.pb.max()); tk=[0,2.5,5]+[t for t in [10,20,40] if t<mx+3]
        ax.set_xticks(tr(np.array(tk,float))); ax.set_xticklabels([('%g'%t) for t in tk],fontsize=8); ax.set_xlim(0,tr(np.array([mx*1.04]))[0])
        ax.plot([cut-0.25,cut+0.25],[-0.95,-0.65],color='k',lw=0.8,clip_on=False); ax.plot([cut-0.05,cut+0.45],[-0.95,-0.65],color='k',lw=0.8,clip_on=False)
    ax.set_ylim(-0.9,n-0.4); ax.set_xlabel(xl,fontsize=8)
    for s_ in ['top','right']: ax.spines[s_].set_visible(False)
def orp(ax,df,col):
    n=len(df); yy=np.arange(n)[::-1]; ax.axvline(1,color='0.4',lw=0.6,ls='--')
    for i,r in df.iterrows():
        k=n-1-df.index.get_loc(i); ax.plot([r.lo,r.hi],[k,k],color=col,lw=1.0); ax.plot(r.OR,k,'o',ms=3.2,color=col,mec='none' if r.p>=0.05 else 'k',mew=0.5)
        if r.p<0.05: ax.text(r.hi*1.15,k,'*',va='center',fontsize=8)
    ax.set_xscale('log'); ax.set_xlim(0.3,14); ax.set_xticks([0.5,1,2,5,10]); ax.set_xticklabels(['0.5','1','2','5','10'],fontsize=8); ax.minorticks_off(); ax.set_yticks(yy); ax.set_yticklabels([]); ax.set_ylim(-0.9,n-0.4)
    ax.set_xlabel('OR (95% CI)',fontsize=8); ax.tick_params(length=2,width=0.5)
    for s_ in ['top','right']: ax.spines[s_].set_visible(False)
d1=tab(A,B,FN,[feats[k] for k in FN]); kk,mm=motifs(A,B); d2=tab(A,B,kk,mm)
lo_mask=Lm.locus_outlier.values; d3=tab(A,B,['Length outlier'],[lo_mask])
print(d1.round(3).to_string()); print(d2.round(3).to_string()); print(d3.round(3).to_string())
d1.to_csv(C+'fig1/fig3v5_features_INTERNAL.csv',index=False); d2.to_csv(C+'fig1/fig3v5_motifs_INTERNAL.csv',index=False)
# haplotype-level enrichment (MH)
mh={}
for nm in ['any','up','dn']:
    okk=L[((L['a_'+nm]+L['b_'+nm])>0)&((L['a_'+nm]+L['c_'+nm])>0)&(L['d_'+nm]>0)]
    st=StratifiedTable([np.array([[r['a_'+nm],r['b_'+nm]],[r['c_'+nm],r['d_'+nm]]],float) for _,r in okk.iterrows()]); lo,hi=st.oddsratio_pooled_confint(); mh[nm]=(float(st.oddsratio_pooled),float(lo),float(hi))
fig=plt.figure(figsize=(11.5,6.1)); gs=GridSpec(1,2,figure=fig,width_ratios=[0.95,4.0],left=0.03,right=0.985,bottom=0.09,top=0.93,wspace=0.20)
axA=fig.add_subplot(gs[0]); axA.set_xlim(0,1); axA.set_ylim(0,1); axA.axis('off')
boxes=[(f"{len(L):,} loci",f"{int(L.n_hap.sum())/1e6:.0f} M valid haplotype-locus units",CT),
 (f"{len(Hh):,} outlier haplotypes",f"|z| >= 5, |shift| >= 0.20 within\nancestry; {len(up):,} hyper,\n{len(dn):,} hypo",CH),
 (f"{int((L.nout>0).sum()):,} loci with >= 1",f"{int((L.nout>=5).sum()):,} with >= 5; {int((L.nout>=20).sum()):,} with >= 20",CT),
 (f"{int(L.mo_locus.sum()):,} outlier loci",f"outlier haplotypes in >= {RATE*100:.1f}% of\nhaplotypes (about {RATE/(len(Hh)/L.n_hap.sum()):.0f}x genome-wide)",CH)]
hh=0.20; ys=[0.78,0.53,0.28,0.03]
for (a,b,c),y in zip(boxes,ys):
    axA.add_patch(FancyBboxPatch((0.03,y),0.94,hh,boxstyle='round,pad=0.01,rounding_size=0.02',fc=c,ec='none',alpha=0.9 if c==CT else 1.0))
    axA.text(0.5,y+hh*0.70,a,ha='center',va='center',fontsize=8,fontweight='bold',color='k' if c==CT else 'w')
    axA.text(0.5,y+hh*0.28,b,ha='center',va='center',fontsize=7,color='k' if c==CT else 'w')
for y0,y1 in zip(ys[:-1],ys[1:]): axA.add_patch(FancyArrowPatch((0.5,y0-0.005),(0.5,y1+hh+0.005),arrowstyle='-|>',mutation_scale=7,color='0.35',lw=0.8))
right=GridSpecFromSubplotSpec(2,4,subplot_spec=gs[1],width_ratios=[1.35,0.9,1.35,0.9],wspace=0.10,hspace=0.65,height_ratios=[1.9,1.0])
axB=fig.add_subplot(right[0,0]); bars(axB,d1,CH,CT); axB.set_title('Genomic element / CpG island',fontsize=8,loc='left')
axB.legend(handles=[plt.Rectangle((0,0),1,1,fc=CH),plt.Rectangle((0,0),1,1,fc=CT)],labels=[f'Outlier loci ({int(A.sum()):,})',f'Other loci ({int(B.sum()):,})'],fontsize=7,frameon=False,loc='upper right',bbox_to_anchor=(1.0,1.0)); axB.set_xlim(0,100); axB.set_xticks([0,20,40,60])
axC=fig.add_subplot(right[0,1]); orp(axC,d1,CH)
axD=fig.add_subplot(right[0,2]); bars(axD,d2,CH,CT,cut=5); axD.set_title('Repeat motif (>= 1%)',fontsize=8,loc='left')
axE=fig.add_subplot(right[0,3]); orp(axE,d2,CH)
axV=fig.add_subplot(right[1,0:2]); axV.set_xlim(0,10); axV.set_ylim(-1.6,2.0); axV.set_aspect('equal'); axV.axis('off')
from matplotlib.patches import Circle
from scipy.optimize import brentq
NM=int(A.sum()); NL=int(np.asarray(lo_mask)[np.asarray(A|B)].sum()); NO=int((np.asarray(A)&np.asarray(lo_mask)).sum())
R2=1.5; R1=R2*np.sqrt(NM/NL)
def lens(dd): return R1**2*np.arccos((dd**2+R1**2-R2**2)/(2*dd*R1))+R2**2*np.arccos((dd**2+R2**2-R1**2)/(2*dd*R2))-0.5*np.sqrt((-dd+R1+R2)*(dd+R1-R2)*(dd-R1+R2)*(dd+R1+R2))
dd=brentq(lambda x: lens(x)-NO/NL*np.pi*R2**2, R2-R1+1e-6, R2+R1-1e-6)
cx2=3.0; cx1=cx2+dd
axV.add_patch(Circle((cx2,0.25),R2,fc=CT,ec='none',alpha=0.8)); axV.add_patch(Circle((cx1,0.25),R1,fc=CH,ec='none',alpha=0.65))
axV.text(cx2-0.7,0.25,f'{NL-NO:,}',ha='center',va='center',fontsize=7)
axV.text(cx1+R1*0.35,0.25,f'{NO:,}',ha='center',va='center',fontsize=7,fontweight='bold',color='k')
axV.text(cx1+R1+0.15,0.25,f'{NM-NO:,}',ha='left',va='center',fontsize=7)
axV.text(cx2,-1.4,'Length outlier loci (Fig 1)',ha='center',va='top',fontsize=7); axV.text(cx1+0.5,1.95,'Methylation outlier loci',ha='center',va='bottom',fontsize=7)

axH=fig.add_subplot(right[1,3]); axH.set_xlim(0,6); axH.set_ylim(-1.6,2.0); axH.set_aspect('equal'); axH.axis('off')
_calls=set(pd.read_csv(C+'cpg_all/susie_all_INTERNAL.csv').idx.astype(int)); _mo=set(L.loc[L.mo_locus,'idx'].astype(int))
nC=len(_calls); nM=len(_mo); nI=len(_calls&_mo); print('VENN2',nC,nM,nI)
RC=1.2; RM=RC*np.sqrt(nM/nC)
def lens2(dd): return RM**2*np.arccos((dd**2+RM**2-RC**2)/(2*dd*RM))+RC**2*np.arccos((dd**2+RC**2-RM**2)/(2*dd*RC))-0.5*np.sqrt((-dd+RM+RC)*(dd+RM-RC)*(dd-RM+RC)*(dd+RM+RC))
if nI>0 and nI<min(nC,nM):
    d2=brentq(lambda x: lens2(x)-nI/nC*np.pi*RC**2, abs(RC-RM)+1e-6, RC+RM-1e-6)
else: d2=RC+RM+0.1
ax1=1.5; ax2=ax1+d2
axH.add_patch(Circle((ax1,0.25),RC,fc=CT,ec='none',alpha=0.8)); axH.add_patch(Circle((ax2,0.25),RM,fc=CH,ec='none',alpha=0.65))
axH.text(ax1-0.45,0.25,f'{nC-nI:,}',ha='center',va='center',fontsize=7); axH.text(ax2+RM*0.2,0.25,f'{nI:,}',ha='center',va='center',fontsize=7,fontweight='bold'); axH.text(ax2+RM+0.1,0.25,f'{nM-nI:,}',ha='left',va='center',fontsize=7)
axH.text(ax1,-1.4,'Fig 2 cross-fit calls',ha='center',va='top',fontsize=7); axH.text(ax2,1.95,'Fig 3 outlier loci',ha='center',va='bottom',fontsize=7)
axF2=fig.add_subplot(right[1,2]); orp(axF2,d3,CH); axF2.set_title('Locus-level enrichment',fontsize=8,loc='left')
align_letters(fig,[[('A',axA)],[('B',axB),('F',axV)],[('C',axC)],[('D',axD),('G',axF2)],[('E',axE),('H',axH)]])
PAL.save(fig,FIG+'fig3v5_methoutliers_f1format.png',dpi=300,bbox_inches='tight'); print('saved fig3v5')
