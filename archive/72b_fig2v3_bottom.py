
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
P=pd.read_csv(HERE+'outputs/fig1/primary_step_graded_pip95.csv'); s=pd.DataFrame({'idx':P.idx.astype(int).values}); s['cls3']=np.where(P.cls=='step_off','step',np.where(P.cls=='graded','graded','excl')); print('primary classes',s.cls3.value_counts().to_dict(),flush=True)
exec(chr(10).join(L[20:65]))
from figlib import *
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from PIL import Image
bg=(cl=='excl')&ok; a1=(cl=='step')&ok; a2=(cl=='graded')&ok
print('n step',int(a1.sum()),'graded',int(a2.sum()),'background',int(bg.sum()),flush=True)
bg2=(cl=='excl')&ok; print('strict background n',int(bg2.sum()),flush=True)
for nm,a in (('step',a1),('graded',a2)):
    t1=tab(a,bg2,FN,[feats[k] for k in FN]); t2=tab(a,bg2,MK,[(mot==k)&ok for k in MK]); t1.to_csv(C+'fig1/fig2v2strict_%s_element.csv'%nm,index=False); t2.to_csv(C+'fig1/fig2v2strict_%s_motif.csv'%nm,index=False); print('STRICT',nm); print(t1.round(2).to_string()); print(t2.round(2).to_string(),flush=True)
res={}
for nm,a in (('step',a1),('graded',a2)):
    res[nm+'_el']=tab(a,bg,FN,[feats[k] for k in FN]); res[nm+'_mo']=tab(a,bg,MK,[(mot==k)&ok for k in MK])
    res[nm+'_el'].to_csv(C+'fig1/fig2v2final_%s_element.csv'%nm,index=False); res[nm+'_mo'].to_csv(C+'fig1/fig2v2final_%s_motif.csv'%nm,index=False)
    print(nm,'ELEMENT'); print(res[nm+'_el'].round(2).to_string()); print(nm,'MOTIF'); print(res[nm+'_mo'].round(2).to_string(),flush=True)
SC,GC,BG='#0072B2','#E69F00','#B3B3B3'
def logi(p,x): return p[0]+(p[1]-p[0])/(1+np.exp(-(x-p[2])/p[3]))
fig=plt.figure(figsize=(7.6,1.9)); gs=GridSpec(1,4,figure=fig,wspace=0.35)
ex=[(7358,'Step-off',SC),(10585,'Step-off',SC),(6075,'Graded',GC),(8835,'Graded',GC)]
for k,(ix,t,col) in enumerate(ex):
    a=fig.add_subplot(gs[0,k]); sx=S[ix]; x,y,n,p=sx['x'],sx['y'],sx['n'],sx['p']
    a.scatter(x,y,s=4+14*np.sqrt(n/n.max()),color=col,lw=0,alpha=0.85); gx=np.linspace(x.min(),x.max(),400); a.plot(gx,logi(p,gx),color='k',lw=1)
    a.set_title(t,fontsize=8,color=col,fontweight='bold'); a.tick_params(labelsize=7); a.set_xlabel('Repeat units',fontsize=7)
    if k==0: a.set_ylabel('Flank methylation',fontsize=7)
    if k==0: a.text(-0.35,1.14,'D',transform=a.transAxes,fontsize=10,fontweight='bold')
fig.subplots_adjust(bottom=0.25, top=0.80)
PAL.save(fig,HERE+'outputs/figs/fig2v3_bottom',dpi=300)
print('bottom saved',flush=True)
