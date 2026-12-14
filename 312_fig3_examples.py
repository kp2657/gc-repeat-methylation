# 153b: Fig 3 panel B on extended calls (141); white gaps; black squares = CpGs with |called mean - ref mean|>0.3. Derived from 139c.
# 139c: Fig 3 v9 panel B -- example loci heatmaps. Selection rule (one rule, all loci): length-dependent (BH<0.05), repeat-supported (SuSiE repeat PIP>0.95),
# ranked by permutation p then log2 enrichment; top 2 per direction (gain/loss). Reference alleles shown separately from called alleles; called block height is proportional to the called fraction.
import os,sys,importlib.util,glob
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/')
sys.path.insert(0,HERE); from config import IN,OUT
from figlib import *
import numpy as np, pandas as pd
CA=OUT+'cpg_all/'; FIG=OUT+'figs/'
NEX=int(os.environ.get('NEX','2')); NR=60; FL=12
K=pd.read_csv(CA+'run133d_all_calls_INTERNAL.csv')
cond=pd.read_csv(os.path.expanduser('~/fig3_cond_all_INTERNAL.csv'));en=pd.read_csv(CA+'enrich135_all_INTERNAL.csv')
fin=cond[cond.r2][['idx']].merge(en[['idx','pperm','pobs']],on='idx')
rows=[]
for j_,g_ in K[K.idx.isin(fin.idx)].groupby('idx'):
    gm=int(g_.grp.mode()[0]);g2=g_[g_.grp==gm]
    rows.append(dict(idx=j_,lo=int(g2.start.median()),hi=int(g2.end.median()),ncpg=int(g2.ncpg.median()),dirv=g2.dir.mode()[0],ncall=len(g2)))
R=pd.DataFrame(rows);ti=pd.DataFrame(__import__('numpy').load(os.path.expanduser('~/trgt_parsed/long_len_loci_major.npy'),allow_pickle=True)) if False else None
cat=pd.read_csv(OUT+'fig1/variable_repeat_flags.csv')[['bed_idx','chrom','s']].rename(columns={'bed_idx':'idx'})
d=fin.merge(R,on='idx').merge(cat,on='idx');d['lo']=d.lo+d.s;d['hi']=d.hi+d.s;d=d[(d.ncpg>=5)&(d.idx!=6940)].copy();d['dir']=d.dirv.astype(str).map(lambda x:'gain' if x in ('1','+1','gain','up','1.0') else 'loss')
co=pd.read_csv(CA+'fig3_coherence157_INTERNAL.csv')[['idx','n','purity','maxcov','dom']]
d=d.merge(co,on='idx');d['dir']=d.dom
d=d.merge(cond[['idx','ncalled','nassessed']],on='idx');d['fa']=d.ncalled/d.nassessed;d=d[(d.n>=30)&(d.purity>=0.9)&(d.maxcov>=0.9)&(d.fa<=0.05)].sort_values(['pperm','n'],ascending=[True,False])
sel=pd.concat([d[d.dir=='gain'].head(NEX),d[d.dir=='loss'].head(NEX)]);sel.to_csv(CA+'fig3v15_B_examples_INTERNAL.csv',index=False);print(sel[['idx','chrom','lo','hi','dir','ncpg','pperm','n','purity','maxcov']].to_string())
sp=importlib.util.spec_from_file_location('m136',HERE+'153a_allele_effect141_mod.py'); b=importlib.util.module_from_spec(sp); sp.loader.exec_module(b); m=b.m
bed=[l.rstrip().split(chr(9)) for l in open(IN+'trgt_v2/adv12034.trgt.bed')]
def matrix(j):
    ixs=np.array(sorted(set(b.build_XY(j)[0].tolist())))
    parts=[m.mm[f][m.ST[f,j]:m.EN[f,j]] for f in range(len(m.mm)) if m.EN[f,j]>m.ST[f,j]]
    a=np.concatenate(parts); a=a[(a['h']==1)|(a['h']==2)]
    hid=a['p'].astype(np.int64)*2+(a['h']-1); uh,hi=np.unique(hid,return_inverse=True); up,ci=np.unique(a['pos'],return_inverse=True)
    cov=np.zeros((len(uh),len(up)),np.float32); nm=np.zeros_like(cov); cov[hi,ci]=a['cov']; nm[hi,ci]=a['nm']
    f=np.where(cov>=5,nm/np.maximum(cov,1),np.nan); hg=m.pg[(uh//2).astype(int)]; isal=np.isin(uh//2,ixs)
    return uh,up,f,hg,isal
from matplotlib.colors import LinearSegmentedColormap
CM=LinearSegmentedColormap.from_list('meth',['#FFF7E0','#F2C14E','#C26A12','#5A2A05']); CM.set_bad('white')
def stitch(v,xs):
    ok=np.isfinite(v)
    return np.interp(xs,xs[ok],v[ok]) if ok.sum()>1 else v
NR=36; NC=10; n=len(sel); GAIN='#009E73'; LOSS='#CC79A7'
fig=plt.figure(figsize=(2.4*n,5.8)); gs=fig.add_gridspec(4,n,height_ratios=[0.45,1.5,NR/10,NC/10],hspace=0.14,wspace=0.3,left=0.1,right=0.90,top=0.82,bottom=0.12); info=[]; rng=np.random.default_rng(1)
for c,(_,r) in enumerate(sel.iterrows()):
    j=int(r.idx); uh,up,f,hg,isal=matrix(j); bs=int(bed[j][1]); rl,rh=r.lo-bs,r.hi-bs
    kc=K[K.idx==j]; g=int(kc.grp.mode()[0]); kc=kc[kc.grp==g]; pos={h:i for i,h in enumerate(uh)}
    cf=np.array([((kc.start.values<=u_)&(kc.end.values>=u_)).mean() for u_ in up]); inreg=np.where(cf>=0.5)[0]
    if len(inreg)<5:
        w5=np.convolve(cf,np.ones(5),'valid'); s0=int(np.argmax(w5)); inreg=np.arange(s0,s0+5)
    inreg=np.arange(inreg.min(),inreg.max()+1); c0=max(inreg[0]-FL,0); c1=min(inreg[-1]+FL+1,len(up)); cols=np.arange(c0,c1)
    ca=[]; cal=[]
    for p_,h_,s_,e_ in zip(kc.person,kc.hap,kc.start,kc.end):
        q_=int(p_)*2+int(h_)-1
        if q_ in pos:
            cal.append(pos[q_])
            if ((up[inreg]>=s_)&(up[inreg]<=e_)).mean()>=0.8: ca.append(pos[q_])
    called=np.array(sorted(set(cal))); called_disp=np.array(sorted(set(ca)))
    cvr=np.isfinite(f[:,inreg]).sum(1)>=max(3,int(0.6*len(inreg))); refm=np.where((hg==g)&cvr&isal)[0]; kall=K[K.idx==j]; called_any=np.array(sorted({pos[int(p_)*2+int(h_)-1] for p_,h_ in zip(kall.person,kall.hap) if (int(p_)*2+int(h_)-1) in pos}),dtype=int); refm=np.setdiff1d(refm,called_any)
    nref=len(refm)+len(called); cj=cond[cond.idx==j].iloc[0]; frac=float(cj.ncalled)/float(cj.nassessed); col=GAIN if r.dir=='gain' else LOSS
    rs=refm[np.argsort(np.nanmean(f[refm][:,inreg],axis=1))]; rs=rs[np.linspace(0,len(rs)-1,min(NR,len(rs))).astype(int)]
    cs=called_disp[rng.permutation(len(called_disp))[:NC]]; cs=cs[np.argsort(np.nanmean(f[cs][:,inreg],axis=1))]
    rm=np.nanmedian(np.nanmean(f[refm][:,inreg],axis=1)); sh=np.nanmean(f[called_disp][:,inreg],axis=1)-rm; print('LOCUS',j,'region CpGs',len(inreg),'width bp',int(up[inreg[-1]]-up[inreg[0]]),'called',len(called),'covering region',len(called_disp),'frac |shift|>=0.3: %.2f'%np.mean(np.abs(sh)>=0.3),'median shift %.2f'%np.nanmedian(sh))
    cols=np.array([c_ for c_ in cols if np.isfinite(f[refm][:,c_]).mean()>=0.5 and np.isfinite(f[called_disp][:,c_]).mean()>=0.5]) if len(called_disp)>0 else cols
    ab=fig.add_subplot(gs[0,c]); ab.barh([0],[1-frac],color='#BDBDBD',height=0.6); ab.barh([0],[frac],left=1-frac,color=col,height=0.6); ab.set_xlim(0,1); ab.set_ylim(-0.5,1.6); ab.axis('off')
    ab.text(0.02,0,'Reference %.1f%%'%(100*(1-frac)),va='center',ha='left',fontsize=7,color='k'); ab.text(1.0,0.75,'Called %.1f%%'%(100*frac),va='bottom',ha='right',fontsize=7,color=col,fontweight='bold')
    ab.set_title('%s:%s\n%s in called alleles'%(r.chrom,format(int(r.lo),','),'Gain' if r.dir=='gain' else 'Loss'),fontsize=7,pad=14)
    a1=fig.add_subplot(gs[2,c]); a2=fig.add_subplot(gs[3,c])
    im=a1.imshow(f[rs][:,cols],aspect='auto',cmap=CM,vmin=0,vmax=1,interpolation='nearest'); a2.imshow(f[cs][:,cols],aspect='auto',cmap=CM,vmin=0,vmax=1,interpolation='nearest')
    for a in (a1,a2):
        a.set_xticks([]); a.set_yticks([])
        for s_ in a.spines.values(): s_.set_visible(False)
        inr=[i for i,cc in enumerate(cols) if cc in set(inreg)]
    a1.text(1.03,0.5,'Reference: %.1f%% of alleles'%(100*(1-frac)),transform=a1.transAxes,rotation=270,ha='left',va='center',fontsize=6.5,color='#555555'); a2.text(1.03,0.5,'Called: %.1f%% of alleles'%(100*frac),transform=a2.transAxes,rotation=270,ha='left',va='center',fontsize=6.5,color=col)
    a1.plot([inr[0]-.5,inr[-1]+.5],[-1.2,-1.2],color=col,lw=3,clip_on=False,solid_capstyle='butt')
    at=fig.add_subplot(gs[1,c]); xs=np.arange(len(cols)); FR=f[refm][:,cols]; mr=np.nanmean(FR,axis=0); q1=np.nanpercentile(FR,25,axis=0); q3=np.nanpercentile(FR,75,axis=0); mc=np.nanmean(f[called_disp][:,cols],axis=0); dd=mc-mr; mr,q1,q3,mc=[stitch(v,xs) for v in (mr,q1,q3,mc)]
    at.axvspan(inr[0]-.5,inr[-1]+.5,color=col,alpha=.10,lw=0); at.fill_between(xs,q1,q3,color='#BDBDBD',alpha=.55,lw=0); at.plot(xs,mr,color='#555555',lw=1.1); at.plot(xs,mc,color=col,lw=1.4)
    big=np.where(np.abs(dd)>=0.3)[0]; pass
    at.set_xlim(-.5,len(cols)-.5); at.set_ylim(0,1); at.set_xticks([]); at.set_yticks([0,.5,1]); at.tick_params(labelsize=7)
    bs_=int(bed[j][1]);be_=int(bed[j][2]);upc=up[cols].astype(float);rs0,re0=0.0,float(be_-bs_)
    def _x(p): return float(np.interp(p,upc,np.arange(len(cols)))) if upc[0]<=p<=upc[-1] else (-0.5 if p<upc[0] else len(cols)-0.5)
    x0,x1=_x(rs0),_x(re0)
    for a_ in (at,a1,a2): a_.axvline(x0,color='k',ls=':',lw=0.8); a_.axvline(x1,color='k',ls=':',lw=0.8)
    at.plot([x0,x1],[-0.07,-0.07],color='k',lw=2.5,clip_on=False,solid_capstyle='butt',transform=at.get_xaxis_transform())
    if rs0>upc[-1] or re0<upc[0]: at.text(0.99 if re0<upc[0] else 0.01,0.93,'Repeat %d bp %s'%(be_-bs_,'<-' if re0<upc[0] else '->'),transform=at.transAxes,ha='right' if re0<upc[0] else 'left',fontsize=7)
    for s_ in ('top','right'): at.spines[s_].set_visible(False)
    if c>0: at.set_yticklabels([])
    else: at.set_ylabel('Mean\nmethylation',fontsize=7)
    nin=int(np.isin(big,[i for i,cc in enumerate(cols) if cc in set(inreg)]).sum()); print('TRACK',j,'CpGs shown',len(cols),'|diff|>=0.3:',len(big),'inside region',nin,'outside region',len(big)-nin)
    if c==0: at.plot([],[],color='#555555',label='Reference mean (band: 25-75%)'); at.plot([],[],'s',ms=2.2,color='k',label='CpG with |difference| > 0.3'); at.plot([],[],color=col,label='Called mean')
    if c==0: a1.set_ylabel('Example reference\nalleles',fontsize=7); a2.set_ylabel('Example called\nalleles',fontsize=7)
    a2.set_xlabel('%d CpGs in region\n(%s reference, %d called alleles)'%(len(inreg),format(len(refm),','),len(called)),fontsize=7)
    info.append((j,g,len(inreg),nref,len(called),frac))
cax=fig.add_axes([0.92,0.3,0.012,0.35]); cb=fig.colorbar(im,cax=cax); cb.set_label('Methylation (0-1)',fontsize=7); cb.set_ticks([0,0.5,1]); cb.ax.tick_params(labelsize=7)
pd.DataFrame(info,columns=['idx','grp','ncpg','nref','ncalled','frac']).to_csv(CA+'fig3v15_B_info_INTERNAL.csv',index=False)
PAL.save(fig,FIG+'fig3v15_B.png',dpi=300); print('saved')
