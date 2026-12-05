# 168: panel B display crop: window = main block where called-allele mean differs from reference mean by >0.10 (gaps up to 5 CpGs merged) +-3 CpGs, always including the repeat +-3 CpGs. Display-only; no call changed. From 166.
# 153b: Fig 3 panel B on extended calls (141); white gaps; black squares = CpGs with |called mean - ref mean|>0.3. Derived from 139c.
# 139c: Fig 3 v9 panel B -- example loci heatmaps. Selection rule (one rule, all loci): length-dependent (BH<0.05), repeat-supported (SuSiE repeat PIP>0.95),
# ranked by permutation p then log2 enrichment; top 2 per direction (gain/loss). Reference alleles shown separately from called alleles; called block height is proportional to the called fraction.
import os,sys,importlib.util,glob
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/')
sys.path.insert(0,HERE); from config import IN,OUT
from figlib import *
import numpy as np, pandas as pd
CA=OUT+'cpg_all/'; FIG=OUT+'figs/'
ALLC=pd.read_csv(CA+'run133d_all_calls_INTERNAL.csv',usecols=['idx','person','hap'])
NEX=int(os.environ.get('NEX','2')); NR=60; FL=6
en=pd.read_csv(CA+'enrich141_all_INTERNAL.csv'); ef=pd.concat([pd.read_csv(f) for f in sorted(glob.glob(CA+'effect141_s*_INTERNAL.csv'))]).drop_duplicates('idx')
cl=pd.read_csv(CA+'susie138_classes_INTERNAL.csv')[['idx','pip_rep']]; ti=pd.read_csv(CA+'region_means141/targets_info_INTERNAL.csv')
d=en.merge(ef[['idx','lfc']],on='idx').merge(cl,on='idx',how='left').merge(ti[['idx','chrom','lo','hi','beta','ncpg']],on='idx')
d=d[d.idx!=6940]; d=d[(d.bh<0.05)&((d.pip_rep>0.95)|d.pip_rep.isna())&(d.ncpg>=5)].copy(); d['dir']=np.where(d.beta>0,'gain','loss')
d=d.sort_values(['pperm','lfc'],ascending=[True,False]); d['o']=d.idx.map({k:i for i,k in enumerate([5395, 7814, 9996, 4371, 2623, 9443])});sel=d[d.idx.isin([5395, 7814, 9996, 4371, 2623, 9443])].sort_values('o'); sel.to_csv(CA+'fig3v12_options_examples_INTERNAL.csv',index=False); print(sel[['idx','chrom','lo','hi','dir','ncpg','pperm','lfc','pip_rep']].to_string())
sp=importlib.util.spec_from_file_location('m136',HERE+'153a_allele_effect141_mod.py'); b=importlib.util.module_from_spec(sp); sp.loader.exec_module(b); m=b.m
bed=[l.rstrip().split(chr(9)) for l in open(IN+'trgt_v2/adv12034.trgt.bed')]
K=pd.read_csv(CA+'run141_137k_all_calls_INTERNAL.csv')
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
    kc=K[K.idx==j]; g=int(kc.grp.mode()[0]); kc=kc[kc.grp==g]; kc_all=kc; kc=kc[(kc['shift']>0)==(r.dir=='gain')]; pos={h:i for i,h in enumerate(uh)}
    cf=np.array([((kc.start.values<=u_)&(kc.end.values>=u_)).mean() for u_ in up]); inreg=np.where(cf>0)[0]
    if len(inreg)<5:
        w5=np.convolve(cf,np.ones(5),'valid'); s0=int(np.argmax(w5)); inreg=np.arange(s0,s0+5)
    inreg=np.arange(inreg.min(),inreg.max()+1); c0=0; c1=len(up); cols=np.arange(c0,c1)
    ca=[]; cal=[]; runs={}
    for p_,h_,s_,e_,sh_ in zip(kc_all.person,kc_all.hap,kc_all.start,kc_all.end,kc_all['shift']):
        q_=int(p_)*2+int(h_)-1
        if q_ in pos:
            cal.append(pos[q_]); runs.setdefault(pos[q_],[]).append((s_,e_))
            if ((up[inreg]>=s_)&(up[inreg]<=e_)).mean()>=0.0 and ((sh_>0)==(r.dir=='gain')): ca.append(pos[q_])
    called=np.array(sorted(set(cal))); called_disp=np.array(sorted(set(ca)))
    cvr=np.isfinite(f[:,inreg]).sum(1)>=max(3,int(0.6*len(inreg))); refm=np.where((hg==g)&cvr&isal)[0]; refm=np.setdiff1d(refm,called)
    _a=ALLC[ALLC.idx==j]; dropped=np.array(sorted(set(pos[int(p_)*2+int(h_)-1] for p_,h_ in zip(_a.person,_a.hap) if int(p_)*2+int(h_)-1 in pos)-set(called.tolist())),dtype=int); refm=np.setdiff1d(refm,dropped); print("DROPPED excluded",j,len(dropped),flush=True)
    nref=len(refm)+len(called); frac=len(called_disp)/max(nref,1); col=GAIN if r.dir=='gain' else LOSS
    rs=refm[np.argsort(np.nanmean(f[refm][:,inreg],axis=1))]; rs=rs[np.linspace(0,len(rs)-1,min(NR,len(rs))).astype(int)]
    cs=called_disp[rng.permutation(len(called_disp))[:NC]]; cs=cs[np.argsort(np.nanmean(f[cs][:,inreg],axis=1))]
    rm=np.nanmedian(np.nanmean(f[refm][:,inreg],axis=1)); sh=np.nanmean(f[called_disp][:,inreg],axis=1)-rm; print('LOCUS',j,'region CpGs',len(inreg),'width bp',int(up[inreg[-1]]-up[inreg[0]]),'called',len(called),'covering region',len(called_disp),'frac |shift|>=0.3: %.2f'%np.mean(np.abs(sh)>=0.3),'median shift %.2f'%np.nanmedian(sh))
    cols=np.array([c_ for c_ in cols if np.isfinite(f[refm][:,c_]).mean()>=0.5 and np.isfinite(f[called_disp][:,c_]).mean()>=0.5]) if len(called_disp)>0 else cols
    rep_len=int(bed[j][2])-bs; hasL=bool((kc.start.values<0).any()); hasR=bool((kc.end.values>rep_len).any())
    if not hasR: cols=cols[up[cols]<=rep_len]
    if not hasL: cols=cols[up[cols]>=0]
    FR0=f[refm][:,cols]; mr0=np.nanmean(FR0,axis=0); mc0=np.nanmean(f[called_disp][:,cols],axis=0)
    dd0=np.abs(mc0-mr0); dev0=np.isfinite(dd0)&(dd0>0.10); rp0=int(np.searchsorted(up[cols],0.5*rep_len))
    if dev0.any():
        blocks=[]; i0=None; gp=0
        for i1 in range(len(dev0)):
            if dev0[i1]:
                if i0 is None: i0=i1
                i_last=i1; gp=0
            elif i0 is not None:
                gp+=1
                if gp>5: blocks.append((i0,i_last)); i0=None
        if i0 is not None: blocks.append((i0,i_last))
        bb=max(blocks,key=lambda b_: np.nansum(dd0[b_[0]:b_[1]+1]))
        lo_=max(min(bb[0]-3,rp0-3),0); hi_=min(max(bb[1]+3,rp0+3),len(cols)-1); cols=cols[lo_:hi_+1]
    ab=fig.add_subplot(gs[0,c]); ab.barh([0],[1-frac],color='#BDBDBD',height=0.6); ab.barh([0],[frac],left=1-frac,color=col,height=0.6); ab.set_xlim(0,1); ab.set_ylim(-0.5,1.6); ab.axis('off')
    ab.text(0.02,0,'Reference %.1f%%'%(100*(1-frac)),va='center',ha='left',fontsize=7,color='k'); ab.text(1.0,0.75,'Called %.1f%%'%(100*frac),va='bottom',ha='right',fontsize=7,color=col,fontweight='bold')
    ab.set_title('%s:%s\n%s in called alleles'%(r.chrom,format(int(r.lo),','),'Gain' if r.dir=='gain' else 'Loss'),fontsize=7,pad=14)
    a1=fig.add_subplot(gs[2,c]); a2=fig.add_subplot(gs[3,c])
    rf_=refm[np.isfinite(f[refm][:,cols]).all(1)]; cf_=called_disp[np.isfinite(f[called_disp][:,cols]).all(1)]; print("FULLSPAN",j,"ref",len(rf_),"called",len(cf_),flush=True)
    if len(rf_)>=5: rs=rf_[np.argsort(np.nanmean(f[rf_][:,inreg],axis=1))]; rs=rs[np.linspace(0,len(rs)-1,min(NR,len(rs))).astype(int)]
    if len(cf_)>=5: cs=cf_[rng.permutation(len(cf_))[:NC]]; cs=cs[np.argsort(np.nanmean(f[cs][:,inreg],axis=1))]
    im=a1.imshow(f[rs][:,cols],aspect='auto',cmap=CM,vmin=0,vmax=1,interpolation='nearest'); a2.imshow(f[cs][:,cols],aspect='auto',cmap=CM,vmin=0,vmax=1,interpolation='nearest')
    for a in (a1,a2):
        a.set_xticks([]); a.set_yticks([])
        for s_ in a.spines.values(): s_.set_visible(False)
    inr=[i for i,cc in enumerate(cols) if cc in set(inreg)]
    a1.text(1.03,0.5,'Reference: %.1f%% of alleles'%(100*(1-frac)),transform=a1.transAxes,rotation=270,ha='left',va='center',fontsize=6.5,color='#555555'); a2.text(1.03,0.5,'Called: %.1f%% of alleles'%(100*frac),transform=a2.transAxes,rotation=270,ha='left',va='center',fontsize=6.5,color=col)
    pass
    at=fig.add_subplot(gs[1,c]); xs=np.arange(len(cols)); FR=f[refm][:,cols]; mr=np.nanmean(FR,axis=0); q1=np.nanpercentile(FR,2.5,axis=0); q3=np.nanpercentile(FR,97.5,axis=0); mc=np.nanmean(f[called_disp][:,cols],axis=0); dd=mc-mr; mr,q1,q3,mc=[stitch(v,xs) for v in (mr,q1,q3,mc)]
    unr=[i for i,cc in enumerate(cols) if cf[cc]>0]; pass; at.fill_between(xs,q1,q3,color='#BDBDBD',alpha=.55,lw=0); at.plot(xs,mr,color='#555555',lw=1.1); at.plot(xs,mc,color=col,lw=1.4,zorder=4)
    big=np.array([i for i,cc in enumerate(cols) if cf[cc]>=0.5],dtype=int); pass; be=int(bed[j][2]); rp0=float(np.interp(0,up[cols],xs)); rp1=float(np.interp(be-bs,up[cols],xs)); rpm=(rp0+rp1)/2; print('REPEAT',j,'x',round(rp0,2),round(rp1,2),'ncols',len(cols),'upmin',int(up[cols][0]),'upmax',int(up[cols][-1]),'replen',be-bs)
    offR=(0>up[cols][-1]); offL=((be-bs)<up[cols][0])
    if offR or offL:
        dd_=int(-up[cols][-1]) if offR else int(up[cols][0]-(be-bs)); at.text(0.99 if offR else 0.01,0.5,('Repeat %d bp →' if offR else '← Repeat %d bp')%dd_,transform=at.transAxes,ha='right' if offR else 'left',va='center',fontsize=7,bbox=dict(fc='white',ec='none',pad=1.0,alpha=0.85))
    else:
        for a_ in (a1,a2,at): a_.axvline(rpm,color='k',lw=0.9,ls=(0,(2,2)),zorder=5)
        at.plot([rpm],[0],'v',ms=4,color='k',clip_on=False,zorder=6)
    at.set_xlim(-.5,len(cols)-.5); at.set_ylim(0,1); at.set_xticks([]); at.set_yticks([0,.5,1]); at.tick_params(labelsize=7)
    for s_ in ('top','right'): at.spines[s_].set_visible(False)
    if c>0: at.set_yticklabels([])
    else: at.set_ylabel('Mean\nmethylation',fontsize=7)
    nin=int(np.isin(big,[i for i,cc in enumerate(cols) if cc in set(inreg)]).sum()); print('TRACK',j,'CpGs shown',len(cols),'|diff|>=0.3:',len(big),'inside region',nin,'outside region',len(big)-nin)
    if c==0: at.plot([],[],color='#555555',label='Reference mean (band: central 95%)'); pass; at.plot([],[],color=col,label='Called alleles (mean)'); at.plot([],[],color='k',ls=(0,(2,2)),lw=0.9,label='Repeat position')
    if c==0: a1.set_ylabel('Example reference\nalleles',fontsize=7); a2.set_ylabel('Example called\nalleles',fontsize=7)
    a2.set_xlabel('%d CpGs shown\n%s reference, %d called\n(%d opposite-direction not shown)'%(len(cols),format(len(refm),','),len(called_disp),len(called)-len(called_disp)),fontsize=7)
    info.append((j,g,len(inreg),nref,len(called),frac))
cax=fig.add_axes([0.92,0.3,0.012,0.35]); cb=fig.colorbar(im,cax=cax); cb.set_label('Methylation (0-1)',fontsize=7); cb.set_ticks([0,0.5,1]); cb.ax.tick_params(labelsize=7)
pd.DataFrame(info,columns=['idx','grp','ncpg','nref','ncalled','frac']).to_csv(CA+'fig3v12_options_info_INTERNAL.csv',index=False)
PAL.save(fig,FIG+'fig3v12_options.png',dpi=300); print('saved')
