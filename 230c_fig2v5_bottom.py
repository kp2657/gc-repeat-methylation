import sys,os;sys.path.insert(0,os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline'));import fontguard
# v3: drop significant-not-called grey group; derived from 145
# 145: Fig 2 F-I with two grey groups (testable not significant; significant not called); OR vs pooled testable others. Patched copy of 70b_fig2_strictbg.py

import os,sys,pickle
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/'); sys.path.insert(0,HERE)
L=open(HERE+'43_fig2_methylation_classes.py').read().split(chr(10))
exec(chr(10).join(L[0:11]))
ns={}; _src=open(HERE+'227_fig2_funnel_A2.py').read().split(chr(10)); _k=[i for i,l in enumerate(_src) if l.startswith('fig=plt.figure')][0]; exec(chr(10).join(_src[:_k]),ns)
nass=ns['nass']; ld=ns['ld']; mm=ns['m']; isld=ns['isld']
REP_=set(pd.read_csv(HERE+'outputs/run_2026-12-01/fig2_replicated_INTERNAL.csv').idx.astype(int)); ld=ld[ld.idx.astype(int).isin(REP_)]
s=pd.DataFrame({'idx':np.array(sorted(nass),dtype=int)}); lab=np.array(['indep']*len(s),dtype=object); pos={ix:i for i,ix in enumerate(s.idx)}
for ix,c in zip(ld.idx,ld.cls226):
    if ix in pos: lab[pos[ix]]={'step_off':'step','graded':'graded'}.get(c,'irreg')
print('LD not in assessable',int((~ld.idx.isin(s.idx)).sum()),'labels',pd.Series(lab).value_counts().to_dict(),flush=True)
s['cls3']=lab
exec(chr(10).join(L[20:65]))
from figlib import *
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from PIL import Image
bg=(cl=='indep')&ok; bgA=bg; bgB=bg; a1=(cl=='step')&ok; a2=(cl=='graded')&ok
print('n step',int(a1.sum()),'graded',int(a2.sum()),'background',int(bg.sum()),flush=True)
res={}
for nm,a in (('step',a1),('graded',a2)):
    res[nm+'_el']=tab(a,bg,FN,[feats[k] for k in FN]); res[nm+'_mo']=tab(a,bg,MK,[(mot==k)&ok for k in MK])
    res[nm+'_el'].to_csv(C+'fig1/fig2v3grey_pooled_%s_element.csv'%nm,index=False); res[nm+'_mo'].to_csv(C+'fig1/fig2v3grey_pooled_%s_motif.csv'%nm,index=False)
    print(nm,'ELEMENT'); print(res[nm+'_el'].round(2).to_string()); print(nm,'MOTIF'); print(res[nm+'_mo'].round(2).to_string(),flush=True)
SC,GC,BG='#0072B2','#E69F00','#B3B3B3'; BG2='#E3E3E3'
for nm,a in (('step',a1),('graded',a2)):
    for kind,mk in (('el',[feats[k] for k in FN]),('mo',[(mot==k)&ok for k in MK])):
        res[nm+'_'+kind]['pbB']=tab(a,bgB,res[nm+'_'+kind].name.values,mk)['pb'].values; res[nm+'_'+kind]['pbA']=tab(a,bgA,res[nm+'_'+kind].name.values,mk)['pb'].values; res[nm+'_'+kind].to_csv(C+'fig1/fig2v3grey_%s_%s.csv'%(nm,kind),index=False)
print('groups: step',int(a1.sum()),'graded',int(a2.sum()),'testable not significant',int(bgA.sum()),'significant not called',int(bgB.sum()),flush=True)
def logi(p,x): return p[0]+(p[1]-p[0])/(1+np.exp(-(x-p[2])/p[3]))
fig=plt.figure(figsize=(7.6,5.2)); gs=GridSpec(2,4,figure=fig,height_ratios=[1,1.55],hspace=0.7,wspace=0.35)
import glob,pickle
from scipy.optimize import curve_fit
okg=mm[(mm.cls226=='graded')&isld.reindex(mm.index,fill_value=False)&(mm.n_len>=8)].assign(sc=lambda d:d.r2u*d.snru).sort_values('sc',ascending=False)
cand=[('Step-off',1430,SC),('Step-off',9220,SC)]+[('Graded',int(i),GC) for i in okg.idx.iloc[:10]]
need={c[1] for c in cand}; st={}
for f in sorted(glob.glob(ns['D']+'stash220_c*_INTERNAL.pkl'))+[ns['D']+'stash216_INTERNAL.pkl']:
    pp=pickle.load(open(f,'rb'))
    for k in need:
        if k in pp and k not in st: st[k]=pp[k]
ex=[];ng=0
for t,k,col in cand:
    if k in st and (t!='Graded' or ng<2):
        ex.append((k,t,col)); ng+=(t=='Graded')
ex=ex[:4]; print('examples',ex,flush=True)
for k_,(ix,t,col) in enumerate(ex):
    a=fig.add_subplot(gs[0,k_]); v=st[ix]; v=v[v.n>3]; x=np.asarray(v.index,float); y=(v.m/v.c).values; n=v.n.values.astype(float)
    a.scatter(x,y,s=4+14*np.sqrt(n/n.max()),color=col,lw=0,alpha=0.85)
    try:
        p0=[y[:2].mean(),y[-2:].mean(),np.median(x),max((x.max()-x.min())/10,0.5)]
        pf,_=curve_fit(lambda xx,a_,b_,c_,d_:logi([a_,b_,c_,d_],xx),x,y,p0=p0,sigma=1/np.sqrt(n),maxfev=20000); gx=np.linspace(x.min(),x.max(),400); a.plot(gx,logi(pf,gx),color='k',lw=1)
    except Exception as e: print('fit failed',ix,e,flush=True)
    a.set_title(t,fontsize=8,color=col,fontweight='bold'); a.tick_params(labelsize=7); a.set_xlabel('Repeat units',fontsize=7)
    if k_==0: a.set_ylabel('Region methylation',fontsize=7)
    if k_==0: a.text(-0.35,1.25,'G',transform=a.transAxes,fontsize=10,fontweight='bold')
def two_bars(ax,d1,d2,names):
    y=np.arange(len(names))[::-1]; ax.barh(y+0.25,d1.pa.values,0.23,color=SC); ax.barh(y,d2.pa.values,0.23,color=GC); ax.barh(y-0.25,d1.pbA.values,0.23,color=BG)
    ax.set_yticks(y); ax.set_yticklabels(names,fontsize=7); ax.set_xlabel('% of loci',fontsize=7); ax.tick_params(labelsize=7)
def two_forest(ax,d1,d2):
    y=np.arange(len(d1))[::-1]
    for d,off,col in ((d1,0.14,SC),(d2,-0.14,GC)):
        for yi,(_,r) in zip(y,d.iterrows()):
            ax.plot([max(r.lo,0.02),min(r.hi,300)],[yi+off,yi+off],color=col,lw=1); ax.plot(r.OR,yi+off,'o',color=col,ms=3)
            if r.p<0.05: ax.text(min(r.hi,300)*1.2,yi+off,'*',fontsize=8,va='center')
    ax.axvline(1,color='k',lw=0.6,ls=':'); ax.set_xscale('log'); ax.set_xlim(0.1,10); ax.set_xticks([0.1,0.2,0.5,1,2,5,10]); ax.set_xticklabels(['0.1','0.2','0.5','1','2','5','10']); ax.set_yticks([]); ax.set_xlabel('OR vs independent loci (95% CI)',fontsize=7); ax.tick_params(labelsize=7)
b1=fig.add_subplot(gs[1,0]); two_bars(b1,res['step_el'],res['graded_el'],res['step_el'].name.values); b1.set_title('Genomic element',fontsize=7)
b2=fig.add_subplot(gs[1,1]); two_forest(b2,res['step_el'],res['graded_el'])
b3=fig.add_subplot(gs[1,2]); two_bars(b3,res['step_mo'],res['graded_mo'],res['step_mo'].name.values); b3.set_title('Repeat motif (>=1% of assessable loci)',fontsize=7)
b4=fig.add_subplot(gs[1,3]); two_forest(b4,res['step_mo'],res['graded_mo'])
for ax_,l in ((b1,'H'),(b2,'I'),(b3,'J'),(b4,'K')): ax_.text(-0.2 if l in 'HJ' else -0.1,1.12,l,transform=ax_.transAxes,fontsize=10,fontweight='bold')
from matplotlib.patches import Patch
fig.legend(handles=[Patch(color=SC,label='Step-off (n=%d)'%a1.sum()),Patch(color=GC,label='Graded (n=%d)'%a2.sum()),Patch(color=BG,label='Independent of length (n=%d)'%bgA.sum())],loc='lower center',ncol=3,frameon=False,fontsize=7,bbox_to_anchor=(0.5,0.0))
fig.subplots_adjust(bottom=0.14)
PAL.save(fig,HERE+'outputs/figs/fig2v5_bottom_raw',dpi=300)