# 127: length x flank-methylation scatter for example loci (exploration). Per haplotype: length l1/l2 (arrays_hp_len), flank methylation fm/fc. Red = methylation-first outlier (|z|>=5,|shift|>=0.20 within ancestry).
import os,sys
_src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'120_meth_outliers.py')).read().split(chr(10))[:15]
exec(chr(10).join(_src))
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
C2=HERE+'outputs/cpg_all/'
O=pd.read_csv(C2+'hapout_cap02_loci_INTERNAL.csv'); gk=O.groupby('idx').k_test.sum().sort_values(ascending=False)
top=list(gk.index[:6]); rng=np.random.RandomState(1); mid=list(rng.choice(gk.index[(gk>=5)&(gk<gk.iloc[6])],6,replace=False)); JL=[int(x) for x in top+mid]
fig,axs=plt.subplots(3,4,figsize=(13,8.5)); cols=['#0072B2','#E69F00','#009E73','#CC79A7','#999999']
for ax,j in zip(axs.ravel(),JL):
    f1=fm1[:,j]/np.maximum(fc1[:,j],1); f2=fm2[:,j]/np.maximum(fc2[:,j],1)
    v1=(n1[:,j]>=MINR)&(fc1[:,j]>=MINC); v2=(n2[:,j]>=MINR)&(fc2[:,j]>=MINC)
    x=np.concatenate([l1[:,j][v1],l2[:,j][v2]]).astype(float); y=np.concatenate([f1[v1],f2[v2]]); ga=np.concatenate([g[v1],g[v2]])
    z=np.zeros(len(y),bool)
    for gi in GROUPS:
        m=(ga==gi)
        if m.sum()<MINGRP: continue
        c=np.median(y[m]); sg=max(1.4826*np.median(np.abs(y[m]-c)),SIGFLOOR); z[m]=(np.abs(y[m]-c)/sg>=ZT)&(np.abs(y[m]-c)>=DT)
    ok=np.isfinite(x)&(x>0); ax.scatter(x[ok&~z],y[ok&~z],s=2,alpha=0.15,c='0.35',lw=0); ax.scatter(x[ok&z],y[ok&z],s=7,c='#D55E00',lw=0)
    ax.set_xscale('log'); ax.set_title('idx %d  (%d outliers)'%(j,int((z&ok).sum())),fontsize=8); ax.tick_params(labelsize=7)
for ax in axs[:,0]: ax.set_ylabel('flank methylation',fontsize=8)
for ax in axs[-1]: ax.set_xlabel('haplotype repeat length',fontsize=8)
plt.tight_layout(); plt.savefig(HERE+'outputs/figs/fig_len_x_meth_examples.png',dpi=130); print('saved127',JL)
