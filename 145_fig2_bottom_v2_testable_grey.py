# 145: Fig 2 F-I with two grey groups (testable not significant; significant not called); OR vs pooled testable others. Patched copy of 70b_fig2_strictbg.py

import os,sys,pickle
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/'); sys.path.insert(0,HERE)
L=open(HERE+'43_fig2_methylation_classes.py').read().split(chr(10))
exec(chr(10).join(L[0:11]))
M=pd.read_csv(C+'fig1/allele_anc_meta_cr2.csv'); M=M.rename(columns={M.columns[0]:'idx'}) if 'idx' not in M.columns else M
F=pd.read_csv(C+'fig1/rep_step_graded_final.csv').set_index('idx'); S=pickle.load(open(C+'fig1/rep_eqw_means.pkl','rb'))
rep=(M.q0<0.05)&(M.eff_m.abs()>=0.025)&M.agree
s=pd.DataFrame({'idx':M.idx.astype(int).values}); lab=np.array(['other']*len(s),dtype=object)
for i,(ix,r) in enumerate(zip(s.idx,rep)):
    if not r: continue
    lab[i]={'step_off':'step','graded':'graded'}.get(F.loc[ix,'cls'],'excl') if ix in F.index else 'excl'
s['cls3']=lab
exec(chr(10).join(L[20:65]))
from figlib import *
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from PIL import Image
sig=(M.q0.values<0.05); bgB=(sig&(cl!='step')&(cl!='graded'))&ok; bgA=(~sig)&ok; bg=(bgA|bgB)&ok; a1=(cl=='step')&ok; a2=(cl=='graded')&ok
print('n step',int(a1.sum()),'graded',int(a2.sum()),'background',int(bg.sum()),flush=True)
bg2=(cl=='excl')&ok; print('strict background n',int(bg2.sum()),flush=True)
for nm,a in (('step',a1),('graded',a2)):
    t1=tab(a,bg2,FN,[feats[k] for k in FN]); t2=tab(a,bg2,MK,[(mot==k)&ok for k in MK]); t1.to_csv(C+'fig1/fig2strict_%s_element.csv'%nm,index=False); t2.to_csv(C+'fig1/fig2strict_%s_motif.csv'%nm,index=False); print('STRICT',nm); print(t1.round(2).to_string()); print(t2.round(2).to_string(),flush=True)
res={}
for nm,a in (('step',a1),('graded',a2)):
    res[nm+'_el']=tab(a,bg,FN,[feats[k] for k in FN]); res[nm+'_mo']=tab(a,bg,MK,[(mot==k)&ok for k in MK])
    res[nm+'_el'].to_csv(C+'fig1/fig2v2grey_pooled_%s_element.csv'%nm,index=False); res[nm+'_mo'].to_csv(C+'fig1/fig2v2grey_pooled_%s_motif.csv'%nm,index=False)
    print(nm,'ELEMENT'); print(res[nm+'_el'].round(2).to_string()); print(nm,'MOTIF'); print(res[nm+'_mo'].round(2).to_string(),flush=True)
SC,GC,BG='#0072B2','#E69F00','#B3B3B3'; BG2='#E3E3E3'
for nm,a in (('step',a1),('graded',a2)):
    for kind,mk in (('el',[feats[k] for k in FN]),('mo',[(mot==k)&ok for k in MK])):
        res[nm+'_'+kind]['pbB']=tab(a,bgB,res[nm+'_'+kind].name.values,mk)['pb'].values; res[nm+'_'+kind]['pbA']=tab(a,bgA,res[nm+'_'+kind].name.values,mk)['pb'].values; res[nm+'_'+kind].to_csv(C+'fig1/fig2v2grey_%s_%s.csv'%(nm,kind),index=False)
print('groups: step',int(a1.sum()),'graded',int(a2.sum()),'testable not significant',int(bgA.sum()),'significant not called',int(bgB.sum()),flush=True)
def logi(p,x): return p[0]+(p[1]-p[0])/(1+np.exp(-(x-p[2])/p[3]))
fig=plt.figure(figsize=(7.6,5.2)); gs=GridSpec(2,4,figure=fig,height_ratios=[1,1.55],hspace=0.7,wspace=0.35)
ex=[(7271,'Step-off',SC),(11170,'Step-off',SC),(10374,'Graded',GC),(6075,'Graded',GC)]
for k,(ix,t,col) in enumerate(ex):
    a=fig.add_subplot(gs[0,k]); sx=S[ix]; x,y,n,p=sx['x'],sx['y'],sx['n'],sx['p']
    a.scatter(x,y,s=4+14*np.sqrt(n/n.max()),color=col,lw=0,alpha=0.85); gx=np.linspace(x.min(),x.max(),400); a.plot(gx,logi(p,gx),color='k',lw=1)
    a.set_title(t,fontsize=8,color=col,fontweight='bold'); a.tick_params(labelsize=7); a.set_xlabel('Repeat units',fontsize=7)
    if k==0: a.set_ylabel('Flank methylation',fontsize=7)
    if k==0: a.text(-0.35,1.25,'E',transform=a.transAxes,fontsize=10,fontweight='bold')
def two_bars(ax,d1,d2,names):
    y=np.arange(len(names))[::-1]; ax.barh(y+0.3,d1.pa.values,0.19,color=SC); ax.barh(y+0.1,d2.pa.values,0.19,color=GC); ax.barh(y-0.1,d1.pbB.values,0.19,color=BG); ax.barh(y-0.3,d1.pbA.values,0.19,color=BG2)
    ax.set_yticks(y); ax.set_yticklabels(names,fontsize=7); ax.set_xlabel('% of loci',fontsize=7); ax.tick_params(labelsize=7)
def two_forest(ax,d1,d2):
    y=np.arange(len(d1))[::-1]
    for d,off,col in ((d1,0.14,SC),(d2,-0.14,GC)):
        for yi,(_,r) in zip(y,d.iterrows()):
            ax.plot([max(r.lo,0.02),min(r.hi,300)],[yi+off,yi+off],color=col,lw=1); ax.plot(r.OR,yi+off,'o',color=col,ms=3)
            if r.p<0.05: ax.text(min(r.hi,300)*1.2,yi+off,'*',fontsize=8,va='center')
    ax.axvline(1,color='k',lw=0.6,ls=':'); ax.set_xscale('log'); ax.set_xlim(0.02,1000); ax.set_yticks([]); ax.set_xlabel('OR vs other testable loci (95% CI)',fontsize=7); ax.tick_params(labelsize=7)
b1=fig.add_subplot(gs[1,0]); two_bars(b1,res['step_el'],res['graded_el'],res['step_el'].name.values); b1.set_title('Genomic element',fontsize=7)
b2=fig.add_subplot(gs[1,1]); two_forest(b2,res['step_el'],res['graded_el'])
b3=fig.add_subplot(gs[1,2]); two_bars(b3,res['step_mo'],res['graded_mo'],res['step_mo'].name.values); b3.set_title('Repeat motif (>=2% of testable loci)',fontsize=7)
b4=fig.add_subplot(gs[1,3]); two_forest(b4,res['step_mo'],res['graded_mo'])
for ax_,l in ((b1,'F'),(b2,'G'),(b3,'H'),(b4,'I')): ax_.text(-0.2 if l in 'FH' else -0.1,1.12,l,transform=ax_.transAxes,fontsize=10,fontweight='bold')
from matplotlib.patches import Patch
fig.legend(handles=[Patch(color=SC,label='Step-off (n=%d)'%a1.sum()),Patch(color=GC,label='Graded (n=%d)'%a2.sum()),Patch(color=BG,label='Significant, not called (n=%d)'%bgB.sum()),Patch(color=BG2,label='Testable, not significant (n=%d)'%bgA.sum())],loc='lower center',ncol=4,frameon=False,fontsize=7,bbox_to_anchor=(0.5,0.0))
fig.subplots_adjust(bottom=0.14)
PAL.save(fig,HERE+'outputs/figs/fig2_bottom_stepgraded_v2',dpi=300)
top=Image.open(HERE+'outputs/figs/fig2_ancestry_meta_f025_branch.png').convert('RGB'); W=top.size[0]; top=top.crop((0,0,W,int(top.size[1]*0.724)))
bot=Image.open(HERE+'outputs/figs/fig2_bottom_stepgraded_v2.png').convert('RGB'); bot=bot.resize((W,int(bot.size[1]*W/bot.size[0])))
out=Image.new('RGB',(W,top.size[1]+bot.size[1]),'white'); out.paste(top,(0,0)); out.paste(bot,(0,top.size[1])); out.save(HERE+'outputs/figs/fig2_final_v2.png',dpi=(300,300)); out.save(HERE+'outputs/figs/fig2_final_v2.pdf',resolution=300)
print('saved',out.size,flush=True)
