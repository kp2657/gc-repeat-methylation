
import os,sys
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/')
sys.path.insert(0,HERE); from config import IN,OUT
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
from figlib import *
from matplotlib.gridspec import GridSpec,GridSpecFromSubplotSpec
from scipy.stats import fisher_exact
C=OUT; FIG=OUT+'figs/'; H=os.path.expanduser('~')
CI='#8C8C8C'; CS='#D55E00'; CG='#009E73'; SENSC='#1F3A5F'; COL={'sensitive':SENSC,'insensitive':CI,'step-off':CS,'graded':CG,'ambiguous':'#7F6FB5'}
s=pd.read_csv(C+'fig1/fig2_class3_assignment.csv')
RF=pd.read_csv(C+'fig1/fig2_stepoff_refined.csv'); s=s.merge(RF,on='idx',how='left')
stp=(s.d_r2_b>=0.02)&(s.within_ratio<0.5)&(s.jump_b.abs()>=0.05)&(s.cls3!='insensitive')
_q=s.q_delta; _e=s.eff_all.abs(); sensv=(_q<0.05)&(_e>=0.025); insv=(_q>=0.05)&(_e<0.025); shaped=sensv&(s.nbin>=6)
few=sensv&~(s.nbin>=6)
gr_main=shaped&~stp&(s.pearson_b.abs()>=0.5); gr_few=few&(s.nbin>=3)&s.mono_b.fillna(False).astype(bool)&(s.pearson_b.abs()>=0.5)
s['cls3']=np.where(~sensv|(few&~gr_few),'insensitive',np.where(shaped&stp,'step-off',np.where(gr_main|gr_few,'graded','ambiguous')))
s['dir']=np.sign(s.eff_all); s.to_csv(C+'fig1/fig2_class4_assignment.csv',index=False)
NV=12017; NT=len(s); cnt=s.cls3.value_counts(); print(NT,cnt.to_dict())
# ---- annotation by bed idx
bed=[l.rstrip().split('\t') for l in open(IN+'trgt_v2/adv12034.trgt.bed')]
ann=pd.read_csv(C+'fig1/screened_locus_features_gencode.csv')
key=pd.Series(range(len(ann)),index=pd.MultiIndex.from_arrays([ann.chrom,ann.start_0based]))
def find(i):
    c,p=bed[i][0],int(bed[i][1])
    for o in (0,-1,1):
        v=key.get((c,p+o),-1)
        if v>=0: return v
    return -1
ix=np.array([find(int(i)) for i in s.idx]); ok=ix>=0; print('annotated',ok.sum(),'of',len(s))
a2=ann.iloc[np.where(ok,ix,0)].reset_index(drop=True)
reg=a2.GencodeGeneRegion.fillna('intergenic').replace({'CDS':'Exon','exon':'Exon','promoter':'Promoter',"5' UTR":"5′ UTR","3' UTR":"3′ UTR",'intron':'Intron','intergenic':'Intergenic'}).values
isl=(pd.to_numeric(a2.cpgi_distance_bp,errors='coerce').fillna(1e9).values<=0); prom=(reg=='Promoter'); mot=a2.CanonicalMotif.fillna('').values
ELEM=['Promoter',"5′ UTR",'Exon','Intron',"3′ UTR",'Intergenic']
feats={e:(reg==e)&ok for e in ELEM}; feats['CpG island']=isl&ok; feats['Prom. + island']=prom&isl&ok; FN=list(feats)
cl=s.cls3.values
def fish(a,b,x):
    A=(a&x).sum()+.5;B=(a&~x).sum()+.5;Cc=(b&x).sum()+.5;D=(b&~x).sum()+.5
    o=A*D/(B*Cc); se=np.sqrt(1/A+1/B+1/Cc+1/D); p=fisher_exact([[(a&x).sum(),(a&~x).sum()],[(b&x).sum(),(b&~x).sum()]])[1]
    return o,o*np.exp(-1.96*se),o*np.exp(1.96*se),p
def tab(a,b,names,masks):
    r=[]
    for n,x in zip(names,masks):
        o,l,h,p=fish(a,b,x); r.append((n,100*(a&x).sum()/a.sum(),100*(b&x).sum()/b.sum(),o,l,h,p))
    return pd.DataFrame(r,columns=['name','pa','pb','OR','lo','hi','p'])
pool=pd.Series(mot[ok]).value_counts()/ok.sum()*100; MK=[k for k in pool.index if k and pool[k]>=1.0][:10]
def bars(ax,df,ca,cb,cut=None):
    n=len(df); yy=np.arange(n)[::-1]
    tr=(lambda v:v) if cut is None else (lambda v:np.where(v<=cut,v,cut+(v-cut)*0.18))
    ax.barh(yy+0.19,tr(df.pa.values),0.36,color=ca,lw=0); ax.barh(yy-0.19,tr(df.pb.values),0.36,color=cb,lw=0)
    ax.set_yticks(yy); ax.set_yticklabels(df.name,fontsize=8); ax.tick_params(length=2,width=0.5,labelsize=8)
    mx=max(df.pa.max(),df.pb.max())
    if cut is not None and mx>cut*1.3:
        tk=[0,cut/2,cut]+[tt for tt in [10,20,40] if tt<mx+3]
        ax.set_xticks(tr(np.array(tk,float))); ax.set_xticklabels([('%g'%tt) for tt in tk],fontsize=8); ax.set_xlim(0,tr(np.array([mx*1.04]))[0])
        ax.plot([cut-0.25,cut+0.25],[-0.95,-0.65],color='k',lw=0.8,clip_on=False); ax.plot([cut-0.05,cut+0.45],[-0.95,-0.65],color='k',lw=0.8,clip_on=False)
    ax.set_ylim(-0.9,n-0.4); ax.set_xlabel('% of repeats',fontsize=8)
def orp(ax,df,col):
    n=len(df); yy=np.arange(n)[::-1]; ax.axvline(1,color='0.4',lw=0.6,ls='--')
    for k_,(i,r) in enumerate(df.iterrows()):
        k=n-1-k_; ax.plot([r.lo,r.hi],[k,k],color=col,lw=1.0); ax.plot(r.OR,k,'o',ms=3.2,color=col,mec='none' if r.p>=0.05 else 'k',mew=0.5)
        if r.p<0.05: ax.text(min(r.hi*1.15,60),k,'*',va='center',fontsize=8)
    ax.set_xscale('log'); ax.set_xlim(0.1,100); ax.set_xticks([0.2,1,5,25]); ax.set_xticklabels(['0.2','1','5','25'],fontsize=8); ax.minorticks_off()
    ax.set_yticks(yy); ax.set_yticklabels([]); ax.set_ylim(-0.9,n-0.4); ax.set_xlabel('OR (95% CI)',fontsize=8); ax.tick_params(length=2,width=0.5)
# ---- allele-level data for examples
_st=s[s.cls3=='step-off'].sort_values('d_r2_b',ascending=False); print('STEP cands',[(int(r.idx),round(r.jump_b,2),round(r.d_r2_b,2),r.break_b,int(r.nbin)) for _,r in _st.head(8).iterrows()])
EX={'insensitive':[5423,4960],'step-off':[7271,4919],'graded':[11111,5395]}
ph=H+'/cohort_v2/'; A_=ph+'arrays/'; AR=ph+'arrays_roi/'; HL=ph+'arrays_hp_len/'; PT=IN+'trgt_parsed/'
pers=[l.strip() for l in open(H+'/trgt_parsed/persons.txt')]; spers=[l.strip() for l in open(A_+'persons.txt')]; si={p:i for i,p in enumerate(spers)}; sel=np.array([si[p] for p in pers])
ld=lambda f: np.load(f,mmap_mode='r')[sel]
l1=ld(HL+'l1.npy'); l2=ld(HL+'l2.npy'); n1=ld(A_+'n1.npy'); n2=ld(A_+'n2.npy'); m1=ld(AR+'fm1.npy'); m2=ld(AR+'fm2.npy'); c1=ld(AR+'fc1.npy'); c2=ld(AR+'fc2.npy')
Lg=np.load(PT+'long_len_loci_major.npy',mmap_mode='r'); Sh=np.load(PT+'short_len_loci_major.npy',mmap_mode='r')
mlen=np.array([len(b[3].split('MOTIFS=')[1].split(';')[0].split(',')[0]) for b in bed])
def alleles(j):
    L=np.asarray(Lg[j],float)/mlen[j]; S=np.asarray(Sh[j],float)/mlen[j]; a=np.asarray(l1[:,j],float); b=np.asarray(l2[:,j],float); r1=np.asarray(n1[:,j]); r2=np.asarray(n2[:,j])
    cA=np.asarray(c1[:,j],float); cB=np.asarray(c2[:,j],float); mA=np.asarray(m1[:,j],float); mB=np.asarray(m2[:,j],float)
    okb=(r1>=3)&(r2>=3)&~np.isnan(a)&~np.isnan(b)&~np.isnan(L)&~np.isnan(S)&(cA>=5)&(cB>=5)
    gap=L-S; hom=okb&(gap<=0); conf=okb&(gap>3); longA=a>b
    mlong=np.where(longA,mA,mB); clong=np.where(longA,cA,cB); mshort=np.where(longA,mB,mA); cshort=np.where(longA,cB,cA)
    ln=np.concatenate([L[hom],L[hom],L[conf],S[conf]]); mc=np.concatenate([mA[hom],mB[hom],mlong[conf],mshort[conf]]); cc=np.concatenate([cA[hom],cB[hom],clong[conf],cshort[conf]])
    return ln,mc/cc,cc
def runlen(j):
    try: ln,mf,cc=alleles(j)
    except Exception: return 0
    m=~np.isnan(ln); ln=ln[m]; lv=np.round(ln).astype(int); xs=np.array(sorted(pd.Series(lv).value_counts()[lambda v:v>=15].index))
    if len(xs)<2: return len(xs)
    br=np.where(np.diff(xs)>2)[0]; st_=np.r_[0,br+1]; en_=np.r_[br+1,len(xs)]; return int(max(b-a for a,b in zip(st_,en_)))
_ins=s[(s.cls3=='insensitive')&(s.nlev>=25)].sort_values('n',ascending=False).head(150)
pass
pass
EX={'insensitive':[6050],'step-off':[7271],'graded':[11111],'ambiguous':[]}; print('EX',EX)
def gname(i): return '%s:%s'%(bed[i][0],format(int(bed[i][1]),','))
fig=plt.figure(figsize=(11.0,16.5)); gs=GridSpec(4,1,figure=fig,height_ratios=[3.3,1.0,1.0,1.0],hspace=0.42,left=0.03,right=0.985,bottom=0.04,top=0.985)
top=GridSpecFromSubplotSpec(2,1,subplot_spec=gs[0],height_ratios=[1,1.35],hspace=0.55)
topL=GridSpecFromSubplotSpec(1,2,subplot_spec=gs[0],width_ratios=[2.0,4.3],wspace=0.14); Lc=GridSpecFromSubplotSpec(2,1,subplot_spec=topL[0],height_ratios=[1.5,1.25],hspace=0.22)



axA=fig.add_subplot(Lc[0]); axA.set_xlim(0,1); axA.set_ylim(0,1); axA.axis('off')
def box(x_,y_,txt,fc,tc='k'): axA.text(x_,y_,txt,ha='center',va='center',fontsize=8,color=tc,fontweight='bold',bbox=dict(boxstyle='round,pad=0.5',fc=fc,ec='none'))
def arr(x0,y0,x1,y1): axA.annotate('',xy=(x1,y1),xytext=(x0,y0),arrowprops=dict(arrowstyle='-|>',lw=0.8,color='0.3',shrinkA=0,shrinkB=0))
def ln(xs,ys): axA.plot(xs,ys,color='0.3',lw=0.8)
nI=int(cnt.get('insensitive',0)); nSn=NT-nI
box(0.5,0.92,'%s\nVariable repeats'%format(NV,','),BLUE,'w'); arr(0.5,0.855,0.5,0.755); axA.text(0.53,0.805,'%s not testable'%format(NV-NT,','),fontsize=8,color='0.25',va='center')
box(0.5,0.69,'%s\nTestable'%format(NT,','),'#BFD7EA')
ln([0.5,0.5],[0.63,0.575]); ln([0.2,0.75],[0.575,0.575]); arr(0.2,0.575,0.2,0.50); arr(0.75,0.575,0.75,0.50)
box(0.2,0.44,'%s\nInsensitive'%format(nI,','),CI,'k'); box(0.75,0.44,'%s\nSensitive'%format(nSn,','),SENSC,'w')
ln([0.75,0.75],[0.38,0.33]); xs3=[0.17,0.5,0.83]; ln([xs3[0],xs3[-1]],[0.33,0.33])
for x_,c,lab in zip(xs3,['step-off','ambiguous','graded'],['Step-off','Ambiguous','Graded']):
    arr(x_,0.33,x_,0.255); box(x_,0.19,'%s\n%s'%(format(int(cnt.get(c,0)),','),lab),COL[c],'k' if c=='ambiguous' else 'w'); axA.text(x_,0.065,'%d up\n%d down'%(int(((s.cls3==c)&(s.eff_all>0)).sum()),int(((s.cls3==c)&(s.eff_all<0)).sum())),fontsize=8,ha='center',va='center',color='0.25')

axV=fig.add_subplot(Lc[1]); sens_m=(s.cls3.values!='insensitive'); ry=np.sqrt(s.r2_lin.clip(lower=0).values); rx=s.eff_all.values
axV.scatter(rx[~sens_m],ry[~sens_m],s=3,color=CI,lw=0,alpha=0.55,rasterized=True)
axV.scatter(rx[sens_m],ry[sens_m],s=8,color=SENSC,lw=0,alpha=0.9,zorder=3)
axV.axvline(0.025,color='0.4',lw=0.7,ls='--'); axV.axvline(-0.025,color='0.4',lw=0.7,ls='--')
xm=max(abs(np.nanmin(rx)),abs(np.nanmax(rx)))*1.05; ym=np.nanmax(ry)*1.12; axV.set_xlim(-xm,xm); axV.set_ylim(0,ym); axV.set_box_aspect(1); axV.set_anchor('N')
nn=int((sens_m&(rx<0)).sum()); npp=int((sens_m&(rx>0)).sum())
axV.text(-xm*0.52,ym*0.97,'Sensitive (−)\nn = %d'%nn,fontsize=8,ha='center',va='top',color=SENSC,fontweight='bold')
axV.text(xm*0.52,ym*0.97,'Sensitive (+)\nn = %d'%npp,fontsize=8,ha='center',va='top',color=SENSC,fontweight='bold')
axV.text(0,ym*0.97,'Insensitive\nn = %s'%format(int((~sens_m).sum()),','),fontsize=8,ha='center',va='top',color='0.35',fontweight='bold',bbox=dict(fc='w',ec='none',alpha=0.8,pad=1.5))
axV.set_xlabel('Methylation effect of length',fontsize=8); axV.set_ylabel('|r| length vs methylation',fontsize=8); axV.tick_params(labelsize=8,length=2.5)
R=GridSpecFromSubplotSpec(2,3,subplot_spec=topL[1],height_ratios=[1,1.45],hspace=0.45,wspace=0.28)
rng=np.random.default_rng(3)
def schem(ax,c):
    x=np.repeat(np.arange(1,13),14)+rng.uniform(-.3,.3,168)
    if c=='insensitive': yy=0.55+rng.normal(0,.07,168); ln=(0.55,0.55); xs=np.array([0,13]); ys=np.array([0.55,0.55])
    elif c=='step-off': yy=np.interp(x,[0,5,7.5,13],[.3,.3,.7,.7])+rng.normal(0,.07,168); xs=np.array([0,5,7.5,13]); ys=np.array([.3,.3,.7,.7]); ax.axvline(7.5,color=COL[c],lw=0.8,ls=':')
    elif c=='ambiguous':
        xs=np.linspace(0,13,60); f=lambda v:0.35+0.4*np.exp(-((v-6)/2.6)**2)+0.05*np.sin(v*1.2); ys=f(xs); yy=f(x)+rng.normal(0,.07,168)
    else: yy=0.2+0.05*x+rng.normal(0,.07,168); xs=np.array([0,13]); ys=np.array([0.2,0.85])
    ax.scatter(x,yy,s=3,color='0.65',lw=0); ax.plot(xs,ys,color=COL[c],lw=2); ax.set_xlim(0,13); ax.set_ylim(0,1); ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlabel('Allele length →',fontsize=8); ax.set_ylabel('Methylation',fontsize=8)
    ax.set_title('Methylation '+c,fontsize=8,fontweight='bold',color=COL[c],loc='left')
    for sp in ['top','right']: ax.spines[sp].set_visible(False)
axS=[]
for k,c in enumerate(['insensitive','step-off','graded']):
    ax=fig.add_subplot(R[0,k]); schem(ax,c); axS.append(ax)
axE=[]
for k,c in enumerate(['insensitive','step-off','graded']):
    sub=GridSpecFromSubplotSpec(1,1,subplot_spec=R[1,k],wspace=0.12)
    for q,j in enumerate(EX[c]):
        ax=fig.add_subplot(sub[q]); ln,mf,cc=alleles(j)
        lv=np.round(ln).astype(int); df=pd.DataFrame({'l':lv,'m':mf*cc,'c':cc,'n':1}).groupby('l').sum(); df=df[df.n>=15]; df['mm']=df.m/df.c
        xs=df.index.values; br=np.where(np.diff(xs)>2)[0]; st_=np.r_[0,br+1]; en_=np.r_[br+1,len(xs)]; k_=np.argmax([b-a for a,b in zip(st_,en_)])
        df=df.iloc[st_[k_]:en_[k_]]; lo,hi=df.index.min()-0.5,df.index.max()+0.5; m=(ln>=lo)&(ln<=hi)
        ax.scatter(ln[m],mf[m],s=1.2,color='0.7',lw=0,alpha=0.25,rasterized=True)
        xg=np.linspace(lo+0.5,hi-0.5,200); sg=max(1.5,0.04*(hi-lo)); wk=np.exp(-0.5*((xg[:,None]-df.index.values[None,:])/sg)**2)*df.c.values[None,:]; ys=(wk*df.mm.values[None,:]).sum(1)/wk.sum(1)
        ax.plot(xg,ys,'-',color=COL[c],lw=1.6)
        r_=s[s.idx==j].iloc[0]
        if c=='step-off':
            dy=np.gradient(ys,xg); im=int(np.argmax(np.abs(dy))); aft=np.where(np.abs(dy[im:])<0.15*np.abs(dy[im]))[0]
            if len(aft): ax.axvline(xg[im+aft[0]],color=COL[c],lw=0.8,ls=':')
        ax.set_xlim(lo,hi); ax.set_ylim(0.2,1); ax.tick_params(labelsize=8,length=2); ax.set_title(gname(j),fontsize=8,loc='left',pad=2)
        ax.set_xlabel('Repeat units',fontsize=8)
        if q==0 and k==0: ax.set_ylabel('Methylation',fontsize=8)
        else: ax.set_yticklabels([])
        axE.append(ax)

_am=s[s.cls3=='ambiguous']
_few=_am[_am.nbin.fillna(0)<6].assign(sc=lambda d:d.eff_all.abs()*np.sqrt(d.n)).sort_values('sc',ascending=False)
_mid=_am[_am.nbin>=6].assign(sc=lambda d:d.eff_all.abs()*d.d_r2_b.fillna(0)).sort_values('sc',ascending=False)
AMB=[(int(i),'not a clean step or slope') for i in _mid.idx.iloc[:4]]
print('AMB',AMB)
figA=plt.figure(figsize=(11.0,2.9)); axAmb=[]
for q,(j,tag) in enumerate(AMB):
    ax=figA.add_subplot(1,4,q+1); ln_,mf,cc=alleles(j); mm=~np.isnan(ln_); ln_,mf,cc=ln_[mm],mf[mm],cc[mm]
    lv=np.round(ln_).astype(int); df=pd.DataFrame({'l':lv,'m':mf*cc,'c':cc,'n':1}).groupby('l').sum(); df=df[df.n>=15]; df['mm']=df.m/df.c
    lo,hi=(df.index.min()-0.5,df.index.max()+0.5) if len(df)>=2 else (ln_.min()-1,ln_.max()+1); m=(ln_>=lo)&(ln_<=hi)
    ax.scatter(ln_[m],mf[m],s=1.2,color='0.7',lw=0,alpha=0.25,rasterized=True); ax.plot(df.index,df.mm,'-o',color=COL['ambiguous'],lw=1.3,ms=2.5)
    ax.set_xlim(lo,hi); ax.set_ylim(0.2,1); ax.tick_params(labelsize=8,length=2); ax.set_title(gname(j)+'\n'+tag,fontsize=8,loc='left',pad=2); ax.set_xlabel('Repeat units',fontsize=8)
    if q==0: ax.set_ylabel('Methylation',fontsize=8)
    else: ax.set_yticklabels([])
    axAmb.append(ax)
figA.subplots_adjust(left=0.05,right=0.99,bottom=0.22,top=0.8,wspace=0.25); PAL.save(figA,FIG+'figS2_fig2_ambiguous_examples.png',dpi=300,bbox_inches='tight')

# ---- comparison rows (class vs other tested)
tm=np.ones(len(s),bool)
rowsax=[]
for r_i,c in enumerate(['sensitive','step-off','graded']):
    spec=GridSpecFromSubplotSpec(1,4,subplot_spec=gs[1+r_i],width_ratios=[1.35,0.9,1.35,0.9],wspace=0.08)
    a=((cl!='insensitive') if c=='sensitive' else (cl==c))&ok; b=(cl=='insensitive')&ok
    d1=tab(a,b,FN,[feats[k] for k in FN]); d2=tab(a,b,MK,[(mot==k)&ok for k in MK])
    e=fig.add_subplot(spec[0]); bars(e,d1,COL[c],'0.82'); f=fig.add_subplot(spec[1]); orp(f,d1,COL[c])
    g=fig.add_subplot(spec[2]); bars(g,d2,COL[c],'0.82',cut=5); h=fig.add_subplot(spec[3]); orp(h,d2,COL[c])
    e.set_title('Methylation-'+c+' vs insensitive',fontsize=8,fontweight='bold',color=COL[c],loc='left'); g.set_title('Repeat motif (≥2% of testable)',fontsize=8)
    e.legend(handles=[plt.Rectangle((0,0),1,1,color=COL[c]),plt.Rectangle((0,0),1,1,color='0.82')],labels=['%s (n=%d)'%(c,a.sum()),'Insensitive (n=%d)'%b.sum()],fontsize=8,frameon=False,loc='lower right')
    rowsax.append((e,f,g,h)); d1.to_csv(C+'fig1/fig2_%s_element.csv'%c,index=False); d2.to_csv(C+'fig1/fig2_%s_motif.csv'%c,index=False)
fig.canvas.draw()
labs=[('A',axA,0.012),('B',axV,0.050),('C',axS[0],0.035),('D',axE[0],0.035)]
L2=iter('EFGHIJKLMNOP')
for (e,f,g,h) in rowsax:
    for ax_,off in [(e,0.058),(f,0.030),(g,0.058),(h,0.030)]: labs.append((next(L2),ax_,off))
for L_,ax_,off in labs:
    bb=ax_.get_position(); fig.text(max(bb.x0-off,0.006),bb.y1+0.010,L_,fontsize=10,fontweight='bold',ha='left',va='bottom')
import shutil
if os.path.exists(FIG+'fig2_methylation_classes.png'): shutil.copy(FIG+'fig2_methylation_classes.png',FIG+'fig2_methylation_classes_prev.png')
PAL.save(fig,FIG+'fig2_methylation_classes.png',dpi=300,bbox_inches='tight'); print('saved fig2')
