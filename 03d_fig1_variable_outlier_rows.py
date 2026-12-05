
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from matplotlib.patches import FancyBboxPatch
from scipy.stats import fisher_exact, gaussian_kde
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':7,'axes.linewidth':0.6,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
CS='#B4BCC8'; CV='#1F3A93'; CO='#CC79A7'   # screened, variable, outlier (consistent in every panel)
S=G1['S'].copy(); m=G1['m']; y=np.asarray(G1['y'],bool); u=G1['u']; vm=np.asarray(G1['vm'],bool); fl=G1['fl']
key=lambda c,a,b: list(zip(c,a))
ks=pd.Series(key(S.chrom,S.start_0based,S.end_1based))
km=key(m.chrom,m.start_0based,m.end_1based)
pos=pd.Series(range(len(S)),index=ks.values)
ix=np.array([pos.get(k,-1) for k in km]); ok=ix>=0
print('variable matched in screened',ok.sum(),'of',len(m))
V=np.zeros(len(S),bool); V[ix[ok]]=True
O=np.zeros(len(S),bool); O[ix[ok][y[ok]]]=True
reg=S.GencodeGeneRegion.fillna('intergenic').replace({'CDS':'Exon','exon':'Exon','promoter':'Promoter',"5' UTR":"5′ UTR","3' UTR":"3′ UTR",'intron':'Intron','intergenic':'Intergenic'}).values
isl=(pd.to_numeric(S.cpgi_distance_bp,errors='coerce').fillna(1e9).values<=0)
prom=(reg=='Promoter')
print('island frac',isl.mean().round(3),'prom frac',prom.mean().round(3),'V',V.sum(),'O',O.sum())
ELEM=['Promoter',"5′ UTR",'Exon','Intron',"3′ UTR",'Intergenic']
feats={e:(reg==e) for e in ELEM}; feats['CpG island']=isl; feats['Prom. + island']=prom&isl
FN=list(feats)
mot=S.CanonicalMotif.fillna('').values
def fish(a,b,x):
    # a,b boolean group masks; x boolean feature
    A=(a&x).sum()+0.5;B=(a&~x).sum()+0.5;C=(b&x).sum()+0.5;D=(b&~x).sum()+0.5
    o=A*D/(B*C); se=np.sqrt(1/A+1/B+1/C+1/D)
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
def bars(ax,df,ca,cb,cut=None,xmax=None):
    n=len(df); yy=np.arange(n)[::-1]
    tr=(lambda v:v) if cut is None else (lambda v:np.where(v<=cut,v,cut+(v-cut)*0.18))
    ax.barh(yy+0.19,tr(df.pa.values),0.36,color=ca,lw=0); ax.barh(yy-0.19,tr(df.pb.values),0.36,color=cb,lw=0)
    ax.set_yticks(yy); ax.set_yticklabels(df.name,fontsize=7); ax.tick_params(length=2,width=0.5)
    if cut is not None:
        mx=max(df.pa.max(),df.pb.max()); tk=[0,2.5,5]+[t for t in [10,20,40] if t<mx+3]
        ax.set_xticks(tr(np.array(tk,float))); ax.set_xticklabels([('%g'%t) for t in tk],fontsize=7)
        ax.set_xlim(0,tr(np.array([mx*1.04]))[0])
        ax.plot([cut*1.0]*1,[-0.9],marker=None)
        ax.plot([cut-0.25,cut+0.25],[-0.95,-0.65],color='k',lw=0.8,clip_on=False)
        ax.plot([cut-0.05,cut+0.45],[-0.95,-0.65],color='k',lw=0.8,clip_on=False)
    ax.set_ylim(-0.9,n-0.4); ax.set_xlabel('% of repeats',fontsize=7)
def orp(ax,df,col):
    n=len(df); yy=np.arange(n)[::-1]
    ax.axvline(1,color='0.4',lw=0.6,ls='--')
    for i,r in df.iterrows():
        k=n-1-df.index.get_loc(i)
        ax.plot([r.lo,r.hi],[k,k],color=col,lw=1.0); ax.plot(r.OR,k,'o',ms=3.2,color=col,mec='none' if r.p>=0.05 else 'k',mew=0.5)
        if r.p<0.05: ax.text(r.hi*1.15,k,'*',va='center',fontsize=8)
    ax.set_xscale('log'); ax.set_xlim(0.15,8); ax.set_xticks([0.25,0.5,1,2,4]); ax.set_xticklabels(['0.25','0.5','1','2','4'],fontsize=6.5); ax.minorticks_off(); ax.set_yticks(yy); ax.set_yticklabels([]); ax.set_ylim(-0.9,n-0.4)
    ax.set_xlabel('OR (95% CI)',fontsize=7); ax.tick_params(length=2,width=0.5)
def row(spec,A,B,ca,cb,labA,labB,fig):
    sub=GridSpecFromSubplotSpec(1,4,subplot_spec=spec,width_ratios=[1.35,0.9,1.35,0.9],wspace=0.08)
    d1=tab(A,B,FN,[feats[k] for k in FN]); kk,mm=motifs(A,B); d2=tab(A,B,kk,mm)
    e=fig.add_subplot(sub[0]); bars(e,d1,ca,cb); e.set_title('Element / CpG island',fontsize=7)
    f=fig.add_subplot(sub[1]); orp(f,d1,ca)
    g=fig.add_subplot(sub[2]); bars(g,d2,ca,cb,cut=5); g.set_title('Repeat motif (≥1%)',fontsize=7)
    h=fig.add_subplot(sub[3]); orp(h,d2,ca)
    return e,f,g,h,d1,d2

fig=plt.figure(figsize=(8.4,11.0))
gs=GridSpec(3,1,figure=fig,height_ratios=[1.05,0.9,0.9],hspace=0.34,left=0.03,right=0.985,bottom=0.045,top=0.985)
# ---- top block
blk=GridSpecFromSubplotSpec(2,2,subplot_spec=gs[0],width_ratios=[0.85,3.2],wspace=0.12,hspace=0.5)
aA=fig.add_subplot(blk[:,0]); aA.axis('off'); aA.set_xlim(0,1); aA.set_ylim(0,1)
st=[('TRExplorer catalog\n5,599,658','#E3E6EB','k'),('GC-rich repeats\n139,660','#E3E6EB','k'),('Screened\n89,753',CS,'k'),('Variable\n12,020',CV,'w'),('Outlier\n4,435',CO,'k')]
rules=[None,None,'SD ≥1 unit or\n≥0.2% outlier\nalleles (1,500 genomes)','longest allele ≥5× 90th\npct or gap ≥5× spread']
ys=np.linspace(0.93,0.07,5)
for i,(t,c,tc) in enumerate(st):
    aA.text(0.5,ys[i],t,ha='center',va='center',fontsize=7,color=tc,bbox=dict(boxstyle='round,pad=0.45',fc=c,ec='none'))
for i in range(4):
    aA.annotate('',xy=(0.5,ys[i+1]+0.065),xytext=(0.5,ys[i]-0.065),arrowprops=dict(arrowstyle='-|>',lw=0.7,color='0.3'))
aA.text(0.5,(ys[2]+ys[3])/2,'SD ≥1 unit or\n≥0.2% outlier\nalleles',ha='center',va='center',fontsize=5.8,color='0.25',bbox=dict(fc='w',ec='none',pad=0.5))
aA.text(0.5,(ys[3]+ys[4])/2,'≥5× 90th pct\nor gap ≥5× spread',ha='center',va='center',fontsize=5.8,color='0.25',bbox=dict(fc='w',ec='none',pad=0.5))
rng=np.random.RandomState(3)
aB=fig.add_subplot(blk[0,1]); aB.set_xlim(0,10); aB.set_ylim(0,2.6); aB.axis('off')
for yv,lab,sd,c,nout in [(1.9,'Stable locus',0.18,CS,0),(0.6,'Variable locus',0.9,CV,3)]:
    xs=rng.normal(4,sd,60); aB.scatter(xs,yv+rng.uniform(-.2,.2,60),s=6,color=c,lw=0)
    if nout: aB.scatter(rng.uniform(6.2,9,nout),yv+rng.uniform(-.2,.2,nout),s=6,color=c,lw=0)
    aB.text(0,yv+0.45,lab,fontsize=7,fontweight='bold')
aB.annotate('',xy=(9.7,1.25),xytext=(0.3,1.25),arrowprops=dict(arrowstyle='-|>',lw=0.6,color='0.4')); aB.text(5,1.33,'allele length (repeat units)',ha='center',fontsize=6,color='0.35')
aB.set_title('Variability filter across 1,500 genomes',fontsize=7,loc='left')
aC=fig.add_subplot(blk[1,1]); aC.set_xlim(0,10); aC.set_ylim(0,2.2); aC.axis('off')
xs=rng.normal(3,0.5,70); aC.scatter(xs,1.2+rng.uniform(-.2,.2,70),s=6,color=CV,lw=0); aC.scatter([8.6],[1.2],s=14,color=CO,lw=0,zorder=3)
p90=np.percentile(xs,90); aC.plot([p90]*2,[0.8,1.6],color='k',lw=0.7); aC.text(p90,1.75,'90th pct',ha='center',fontsize=6)
aC.annotate('',xy=(8.6,0.55),xytext=(p90,0.55),arrowprops=dict(arrowstyle='<->',lw=0.7,color=CO)); aC.text((p90+8.6)/2,0.28,'longest ≥5× 90th pct  or  gap ≥5× spread',ha='center',fontsize=6,color='0.2')
aC.set_title('Outlier rule',fontsize=7,loc='left')
# ---- variable row (D + E-H)
r2=GridSpecFromSubplotSpec(1,2,subplot_spec=gs[1],width_ratios=[0.95,4.0],wspace=0.32)
aD=fig.add_subplot(r2[0]); sd=fl.sd[fl.variable.astype(bool)].values; sd=sd[sd>0]
g_=np.linspace(np.log10(sd).min()-0.1,np.log10(sd).max()+0.1,400); kd=gaussian_kde(np.log10(sd),bw_method=0.25)(g_)
aD.fill_between(g_,kd,color=CV,alpha=0.85,lw=0); aD.axvline(0,color='k',lw=0.6,ls='--'); aD.set_box_aspect(1); aD.set_anchor('N')
aD.set_xlabel('allele-length SD (log$_{10}$ repeat units)',fontsize=7); aD.set_ylabel('density',fontsize=7); aD.set_title('Variable repeats (n=%d)'%len(sd),fontsize=7)
e2,f2,g2,h2,d1v,d2v=row(r2[1],V,~V&np.ones(len(S),bool),CV,CS,'Variable','Screened',fig)
e2.legend(handles=[plt.Rectangle((0,0),1,1,color=CV),plt.Rectangle((0,0),1,1,color=CS)],labels=['Variable repeats','Other screened'],fontsize=6,frameon=False,loc='lower right',bbox_to_anchor=(1.0,0.0))
# ---- outlier row (I + J-M)
r3=GridSpecFromSubplotSpec(1,2,subplot_spec=gs[2],width_ratios=[0.95,4.0],wspace=0.32)
aI=fig.add_subplot(r3[0]); uv=u[vm]
xo=np.clip(uv.r_p90.values,1,None); yo=np.clip(uv.gap_up.values,0.3,None); o_=uv.outlier.values.astype(bool)
aI.scatter(xo[~o_],yo[~o_],s=1.2,color=CV,lw=0,alpha=0.5,rasterized=True); aI.scatter(xo[o_],yo[o_],s=1.2,color=CO,lw=0,alpha=0.6,rasterized=True)
aI.set_xscale('log'); aI.set_yscale('log'); aI.axvline(5,color='k',lw=0.6,ls='--'); aI.axhline(5,color='k',lw=0.6,ls='--'); aI.set_box_aspect(1); aI.set_anchor('N')
aI.set_xlabel('longest allele / 90th percentile',fontsize=7); aI.set_ylabel('gap / spread (×)',fontsize=7); aI.set_title('Outlier call',fontsize=7)
e3,f3,g3,h3,d1o,d2o=row(r3[1],O,V&~O,CO,CV,'Outlier','Variable',fig)
e3.legend(handles=[plt.Rectangle((0,0),1,1,color=CO),plt.Rectangle((0,0),1,1,color=CV)],labels=['Outlier repeats','Variable repeats'],fontsize=6,frameon=False,loc='lower right',bbox_to_anchor=(1.0,0.0))
fig.canvas.draw()
for ax,l in zip([aA,aB,aC,aD,e2,f2,g2,h2,aI,e3,f3,g3,h3],'ABCDEFGHIJKLM'):
    bb=ax.get_position(); xo_=bb.x0-0.03 if l not in 'ADI' else bb.x0+0.0
    fig.text(max(xo_,0.006) if l!='A' else 0.006,bb.y1+0.012,l,fontsize=10,fontweight='bold')
OUTP=P+'outputs/figs/fig1_main_outlier_repeats'
import shutil,os
if os.path.exists(OUTP+'.png'): shutil.copy(OUTP+'.png',OUTP+'_prev3.png')
fig.savefig(OUTP+'.png',dpi=200); fig.savefig(OUTP+'.pdf')
d1v.assign(grp='variable_vs_screened').to_csv(P+'outputs/fig1/fig1_E_F_variable_vs_screened.csv',index=False); d2v.to_csv(P+'outputs/fig1/fig1_G_H_variable_vs_screened.csv',index=False)
d1o.to_csv(P+'outputs/fig1/fig1_J_K_outlier_vs_variable.csv',index=False); d2o.to_csv(P+'outputs/fig1/fig1_L_M_outlier_vs_variable.csv',index=False)
print('saved'); print(d1v.round(3).to_string()); print(d1o.round(3).to_string())
