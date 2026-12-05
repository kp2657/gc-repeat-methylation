
import os,sys,numpy as np,pandas as pd
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/')
exec(open(HERE+'53_stepgraded_lib.py').read())
from figlib import *
import matplotlib.pyplot as plt
BL,OR,GR='#0072B2','#E69F00','#B3B3B3'
o=pd.read_csv(B+'outlier_methylation_test_v3_signonly.csv'); m=pd.read_csv(B+'allele_anc_meta_cr2.csv').set_index('idx')
o['eff_m']=o.idx.map(m.eff_m); o['q0']=o.idx.map(m.q0); o['agree']=o.idx.map(m.agree); o['inm']=o.idx.isin(m.index)
fig,ax=plt.subplots(2,2,figsize=(7.2,5.6)); (a,b),(c,d)=ax
# A replication rate
fl=[0.01,0.025,0.05]; ids=set(o.idx); mm=m.copy(); mm['out']=mm.index.isin(ids)
ro=[];rn=[]
for f in fl:
    rep=(mm.q0<0.05)&(mm.eff_m.abs()>=f)&mm.agree
    ro.append(100*rep[mm.out].mean()); rn.append(100*rep[~mm.out].mean())
x=np.arange(3); a.bar(x-0.2,ro,0.4,color=OR,label='Outlier-allele loci (n=%d)'%int(mm.out.sum())); a.bar(x+0.2,rn,0.4,color=GR,label='Other testable (n=%d)'%int((~mm.out).sum()))
a.set_xticks(x); a.set_xticklabels([str(f) for f in fl]); a.set_xlabel('Effect floor'); a.set_ylabel('Replicated in Fig 2 test (%)'); a.legend(frameon=False,fontsize=7)
# B fraction of alleles that are outliers
fr=(o.k_out/o.n_alleles).clip(lower=1e-5); b.hist(np.log10(fr),bins=30,color=OR); b.set_xlabel('Outlier alleles / all alleles (log10)'); b.set_ylabel('Loci'); b.axvline(np.log10(fr.median()),color='k',lw=0.8,ls='--'); b.text(np.log10(fr.median())+0.05,b.get_ylim()[1]*0.9,'median %.2f%%'%(100*fr.median()),fontsize=7)
# C effect size shrinkage
h=o[o.hit.astype(bool)&(o.eff_med.abs()>0.05)&o.eff_m.notna()]; print('final hits',int((o.hit.astype(bool)&(o.eff_med.abs()>0.05)).sum()),'testable in Fig2',len(h),'replicated',int(((h.q0<0.05)&(h.eff_m.abs()>=0.025)&h.agree).sum()),'median |eff_m|/|eff_med|',float((h.eff_m.abs()/h.eff_med.abs()).median()),flush=True)
rep=(h.q0<0.05)&(h.eff_m.abs()>=0.025)&h.agree
c.scatter(h.eff_m[~rep],h.eff_med[~rep],s=8,color=GR,lw=0,label='Not replicated (n=%d)'%int((~rep).sum())); c.scatter(h.eff_m[rep],h.eff_med[rep],s=8,color=BL,lw=0,label='Replicated (n=%d)'%int(rep.sum()))
lim=0.5; c.plot([-lim,lim],[-lim,lim],color='k',lw=0.6,ls=':'); c.axhline(0,color='0.8',lw=0.5); c.axvline(0,color='0.8',lw=0.5)
c.set_xlabel('Fig 2 test effect (length-scaled)'); c.set_ylabel('Outlier-allele test effect'); c.legend(frameon=False,fontsize=7)
# D example
j=1409; ln,mf,cc=alleles(j); k=ln==ln; k=~np.isnan(ln)&~np.isnan(mf); ln,mf,cc=ln[k],mf[k],np.maximum(cc[k],1)
kk=int(o[o.idx==j].k_out.iloc[0]); od=np.argsort(-ln,kind='stable'); O=od[:kk]; N=od[kk:]
d.scatter(ln[N],mf[N],s=1.5,color=GR,lw=0,alpha=0.3,rasterized=True); d.scatter(ln[O],mf[O],s=8,color=OR,lw=0)
w=cc; xm=(w*ln).sum()/w.sum(); ym=(w*mf).sum()/w.sum(); sl=(w*(ln-xm)*(mf-ym)).sum()/(w*(ln-xm)**2).sum()
xs=np.array([ln.min(),ln.max()]); d.plot(xs,ym+sl*(xs-xm),color=BL,lw=1,ls='--',label='Linear fit, all alleles')
d.hlines(np.average(mf[N],weights=cc[N]),ln.min(),ln[N].max(),color='k',lw=1); d.hlines(np.average(mf[O],weights=cc[O]),ln[O].min(),ln.max(),color='k',lw=1,label='Mean, normal / outlier')
d.set_xlabel('Repeat units'); d.set_ylabel('Flank methylation'); d.legend(frameon=False,fontsize=7,loc='center left')
d.set_title('idx %d'%j,fontsize=8)
for ax_,l in zip((a,b,c,d),'ABCD'): ax_.text(-0.18,1.05,l,transform=ax_.transAxes,fontsize=10,fontweight='bold')
fig.tight_layout(); PAL.save(fig,HERE+'outputs/figs/figS_outlier_linear_test',dpi=300)
print('saved',ro,rn)
