
import os,sys
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/')+''
sys.path.insert(0,HERE); from config import IN,OUT,THRESH
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
from figlib import *
from matplotlib.gridspec import GridSpec,GridSpecFromSubplotSpec
from matplotlib.patches import FancyBboxPatch,Circle,FancyArrowPatch,Rectangle
from scipy.stats import fisher_exact
C=OUT; FIG=OUT+'figs/'
CT='#F3D58E'; CH='#A65E00'; CO=ORG; CB=BLUE   # tested, hits, outlier repeats, variable
t=pd.read_csv(C+'fig1/outlier_methylation_test_v3_signonly.csv')
FLOOR=0.05
hit=(t.hit.astype(bool)&(t.eff_med.abs()>=FLOOR)).values; sig=((t.q_joint<0.05).values&~hit)
print('tested',len(t),'hits',hit.sum(),'pos',int((t.eff_med[hit]>0).sum()),'neg',int((t.eff_med[hit]<0).sum()),'q<.05 not hit',sig.sum())
ann=pd.read_csv(C+'fig1/screened_locus_features_gencode.csv')
best=None
for off in [0,-1,1]:
    key=pd.Series(range(len(ann)),index=pd.MultiIndex.from_arrays([ann.chrom,ann.start_0based]))
    idx=np.array([key.get((c,p+off),-1) for c,p in zip(t.chrom,t.pos)])
    if best is None or (idx>=0).sum()>(best[1]>=0).sum(): best=(off,idx)
off,ix=best; ok=ix>=0; print('annotation matched',ok.sum(),'of',len(t),'offset',off)
a2=ann.iloc[np.where(ok,ix,0)].reset_index(drop=True)
reg=a2.GencodeGeneRegion.fillna('intergenic').replace({'CDS':'Exon','exon':'Exon','promoter':'Promoter',"5' UTR":"5′ UTR","3' UTR":"3′ UTR",'intron':'Intron','intergenic':'Intergenic'}).values
isl=(pd.to_numeric(a2.cpgi_distance_bp,errors='coerce').fillna(1e9).values<=0); prom=(reg=='Promoter')
mot=a2.CanonicalMotif.fillna('').values
ELEM=['Promoter',"5′ UTR",'Exon','Intron',"3′ UTR",'Intergenic']
feats={e:(reg==e) for e in ELEM}; feats['CpG island']=isl; feats['Prom. + island']=prom&isl; FN=list(feats)
for k in feats: feats[k]=feats[k]&ok
def fish(a,b,x):
    A=(a&x).sum()+0.5;B=(a&~x).sum()+0.5;Cc=(b&x).sum()+0.5;D=(b&~x).sum()+0.5
    o=A*D/(B*Cc); se=np.sqrt(1/A+1/B+1/Cc+1/D); p=fisher_exact([[(a&x).sum(),(a&~x).sum()],[(b&x).sum(),(b&~x).sum()]])[1]
    return o,o*np.exp(-1.96*se),o*np.exp(1.96*se),p
def tab(a,b,names,masks):
    r=[]
    for n,x in zip(names,masks):
        o,l,h,p=fish(a,b,x); r.append((n,100*(a&x).sum()/a.sum(),100*(b&x).sum()/b.sum(),o,l,h,p))
    return pd.DataFrame(r,columns=['name','pa','pb','OR','lo','hi','p'])
def motifs(a,b,thr=1.0):
    c=pd.Series(mot[a]).value_counts()/a.sum()*100; c2=pd.Series(mot[b]).value_counts()/b.sum()*100
    pool=pd.Series(mot[ok]).value_counts()/ok.sum()*100; keep=[k for k in pool.index if k and pool[k]>=thr]
    keep=sorted(keep,key=lambda k:-max(c.get(k,0),c2.get(k,0)))[:14]
    return keep,[mot==k for k in keep]
def bars(ax,df,ca,cb,cut=None):
    n=len(df); yy=np.arange(n)[::-1]
    tr=(lambda v:v) if cut is None else (lambda v:np.where(v<=cut,v,cut+(v-cut)*0.18))
    ax.barh(yy+0.19,tr(df.pa.values),0.36,color=ca,lw=0); ax.barh(yy-0.19,tr(df.pb.values),0.36,color=cb,lw=0)
    ax.set_yticks(yy); ax.set_yticklabels(df.name,fontsize=8); ax.tick_params(length=2,width=0.5,labelsize=8)
    if cut is not None:
        mx=max(df.pa.max(),df.pb.max()); tk=[0,cut/2,cut]+[tt for tt in [10,20,40] if tt<mx+3]
        ax.set_xticks(tr(np.array(tk,float))); ax.set_xticklabels([('%g'%tt) for tt in tk],fontsize=8); ax.set_xlim(0,tr(np.array([mx*1.04]))[0])
        ax.plot([cut-0.25,cut+0.25],[-0.95,-0.65],color='k',lw=0.8,clip_on=False); ax.plot([cut-0.05,cut+0.45],[-0.95,-0.65],color='k',lw=0.8,clip_on=False)
    ax.set_ylim(-0.9,n-0.4); ax.set_xlabel('% of repeats',fontsize=8)
def orp(ax,df,col):
    n=len(df); yy=np.arange(n)[::-1]; ax.axvline(1,color='0.4',lw=0.6,ls='--')
    for i,r in df.iterrows():
        k=n-1-df.index.get_loc(i); ax.plot([r.lo,r.hi],[k,k],color=col,lw=1.0); ax.plot(r.OR,k,'o',ms=3.2,color=col,mec='none' if r.p>=0.05 else 'k',mew=0.5)
        if r.p<0.05: ax.text(min(r.hi*1.15,13),k,'*',va='center',fontsize=8)
    ax.set_xscale('log'); ax.set_xlim(0.1,40); ax.set_xticks([0.2,1,5,25]); ax.set_xticklabels(['0.2','1','5','25'],fontsize=8); ax.minorticks_off()
    ax.set_yticks(yy); ax.set_yticklabels([]); ax.set_ylim(-0.9,n-0.4); ax.set_xlabel('OR (95% CI)',fontsize=8); ax.tick_params(length=2,width=0.5)
fig=plt.figure(figsize=(11.0,13.0)); gs=GridSpec(2,1,figure=fig,height_ratios=[1.35,1.0],hspace=0.30,left=0.03,right=0.985,bottom=0.05,top=0.985)
top=GridSpecFromSubplotSpec(2,2,subplot_spec=gs[0],width_ratios=[1.0,4.2],wspace=0.10,hspace=0.35)
# ---- A funnel
axA=fig.add_subplot(top[:,0]); axA.set_xlim(0,1); axA.set_ylim(0,1); axA.axis('off')
st=[('4,435','Outlier repeats',CO,'k'),('1,100','Tested',CT,'k'),('32','Hits',CH,'w')]
ys=[0.88,0.50,0.12]
for (n,l,c,tc),y_ in zip(st,ys):
    axA.text(0.5,y_,n+'\n'+l,ha='center',va='center',fontsize=8,color=tc,fontweight='bold',bbox=dict(boxstyle='round,pad=0.7',fc=c,ec='none'))
for i,r_ in enumerate(['≥5 outlier alleles with\nmethylation reads','q < 0.05\n|effect| ≥ 0.05\nreplicated,\nconsistent']):
    axA.annotate('',xy=(0.5,ys[i+1]+0.085),xytext=(0.5,ys[i]-0.085),arrowprops=dict(arrowstyle='-|>',lw=0.8,color='0.3'))
    axA.text(0.54,(ys[i]+ys[i+1])/2,r_,ha='left',va='center',fontsize=8,color='0.25')
axA.text(0.5,0.0,'23 hypermethylated,\n9 hypomethylated',ha='center',va='top',fontsize=8,color='0.25')
# ---- B schematic: person -> two alleles -> methylation
axB=fig.add_subplot(top[0,1]); axB.set_xlim(0,100); axB.set_ylim(0,28); axB.axis('off')
axB.add_patch(Circle((5,20),2.6,fc='0.35',ec='none')); axB.add_patch(FancyBboxPatch((1.8,8.5),6.4,9,boxstyle='round,pad=0,rounding_size=2',fc='0.35',ec='none')); axB.text(5,5.5,'Person',ha='center',fontsize=8,fontweight='bold')
rows=[(21.5,'Allele with outlier repeat length',CO,[1,1,1,1,1,1,1,1,1,0],(34,58)),(7.5,"Person's other allele",'0.55',[1,0,1,0,0,1,0,0,1,0],(40,45))]
for y_,lab,col,pat,(x0,x1) in rows:
    axB.add_patch(FancyArrowPatch((9.5,14),(18,y_),arrowstyle='-|>',mutation_scale=7,lw=0.8,color='0.4',shrinkA=0,shrinkB=0))
    axB.add_patch(Rectangle((20,y_-0.9),55,1.8,fc='0.8',ec='none')); axB.add_patch(Rectangle((x0+10,y_-1.7),x1-x0,3.4,fc=col,ec='none'))
    axB.text(20,y_-4.0 if y_<14 else y_+6.9,lab,fontsize=8,fontweight='bold',color='k')
    for j,m_ in enumerate(pat):
        cx=x0+10+1.2+j*(x1-x0-2.4)/9 if (x1-x0)>20 else 22+j*5.5
        axB.plot([cx,cx],[y_+1.7,y_+4.0],color='0.45',lw=0.6); axB.add_patch(Circle((cx,y_+4.6),1.0,fc=('k' if m_ else 'w'),ec='k',lw=0.7))
    axB.text(80,y_,'%d%% of CpGs\nmethylated'%(int(sum(pat)*10)),fontsize=8,va='center')
axB.text(78,27.3,'filled = methylated CpG   open = unmethylated',fontsize=8,color='0.3',va='top',ha='left')
axB.annotate('',xy=(97,19),xytext=(97,10),arrowprops=dict(arrowstyle='-|>',lw=0.8,color='0.3')); axB.text(97,14.4,'effect =\ndifference,\nmedian over\ncarriers',fontsize=8,ha='right',va='center')
# ---- C per-locus scatter, D volcano (squares)
sub=GridSpecFromSubplotSpec(1,2,subplot_spec=top[1,1],wspace=0.55)
axC=fig.add_subplot(sub[1]); axC.scatter(t.base_meth[~hit],t.out_meth[~hit],s=5,color=CT,lw=0,alpha=0.8); axC.scatter(t.base_meth[hit],t.out_meth[hit],s=14,color=CH,lw=0)
axC.plot([0,1],[0,1],color='0.4',lw=0.7,ls='--'); axC.set_xlim(0,1); axC.set_ylim(0,1); axC.set_box_aspect(1); axC.set_anchor('W')
axC.set_xlabel('Methylation, non-outlier alleles',fontsize=8); axC.set_ylabel('Methylation, outlier alleles',fontsize=8); axC.tick_params(labelsize=8,length=2.5); axC.set_title('1,100 tested loci',fontsize=8,loc='left')
axD=fig.add_subplot(sub[0]); yv=-np.log10(t.p_wald.clip(lower=1e-300))
axD.scatter(t.eff_med[~hit&~sig],yv[~hit&~sig],s=5,color=CT,lw=0,alpha=0.8); axD.scatter(t.eff_med[sig],yv[sig],s=7,color='0.55',lw=0); axD.scatter(t.eff_med[hit],yv[hit],s=14,color=CH,lw=0)
axD.axvline(FLOOR,color='0.4',lw=0.7,ls='--'); axD.axvline(-FLOOR,color='0.4',lw=0.7,ls='--');  axD.set_box_aspect(1); axD.set_anchor('W')
axD.set_yscale('symlog',linthresh=10); axD.set_ylim(0,400); axD.set_yticks([0,5,10,30,100,300]); axD.set_yticklabels(['0','5','10','30','100','300']); axD.set_xlabel('Median within-person effect',fontsize=8); axD.set_ylabel('−log$_{10}$ P (Wald)',fontsize=8); axD.tick_params(labelsize=8,length=2.5); axD.set_title('Volcano',fontsize=8,loc='left')
axD.legend(handles=[plt.Line2D([],[],marker='o',ls='',color=CH,ms=4),plt.Line2D([],[],marker='o',ls='',color='0.55',ms=4),plt.Line2D([],[],marker='o',ls='',color=CT,ms=4)],labels=['Hit (32)','q < 0.05, not a hit','Other tested'],fontsize=8,frameon=False,loc='upper right',handletextpad=0.2,borderaxespad=0.1)
# ---- bottom comparison row (hits vs other tested), systematic order
r2=GridSpecFromSubplotSpec(1,4,subplot_spec=gs[1],width_ratios=[1.35,0.9,1.35,0.9],wspace=0.08)
A_=hit&ok; B_=(~hit)&ok
d1=tab(A_,B_,FN,[feats[k] for k in FN]); kk,mm=motifs(A_,B_); d2=tab(A_,B_,kk,[m_&ok for m_ in mm])
e=fig.add_subplot(r2[0]); bars(e,d1,CH,CT); e.set_title('Element / CpG island',fontsize=8)
f=fig.add_subplot(r2[1]); orp(f,d1,CH); g=fig.add_subplot(r2[2]); bars(g,d2,CH,CT,cut=5); g.set_title('Repeat motif (≥1%)',fontsize=8); h=fig.add_subplot(r2[3]); orp(h,d2,CH)
e.legend(handles=[plt.Rectangle((0,0),1,1,color=CH),plt.Rectangle((0,0),1,1,color=CT)],labels=['Hits (n=%d)'%A_.sum(),'Other tested (n=%d)'%B_.sum()],fontsize=8,frameon=False,loc='lower right')
fig.canvas.draw()
for L_,ax_,off in [('A',axA,0.012),('B',axB,0.012),('C',axD,0.045),('D',axC,0.045),('E',e,0.058),('F',f,0.030),('G',g,0.058),('H',h,0.030)]:
    bb=ax_.get_position(); fig.text(max(bb.x0-off,0.006),bb.y1+0.010,L_,fontsize=10,fontweight='bold',ha='left',va='bottom')
d1.to_csv(C+'fig1/fig3_E_F_hits_vs_tested.csv',index=False); d2.to_csv(C+'fig1/fig3_G_H_hits_vs_tested.csv',index=False)
import shutil
if os.path.exists(FIG+'fig3_outlier_methylation_funnel.png'): shutil.copy(FIG+'fig3_outlier_methylation_funnel.png',FIG+'fig3_outlier_methylation_funnel_prev_91hit.png')
PAL.save(fig,FIG+'fig3_outlier_methylation_funnel.png',dpi=300,bbox_inches='tight'); print('saved fig3'); print(d1.round(3).to_string())
