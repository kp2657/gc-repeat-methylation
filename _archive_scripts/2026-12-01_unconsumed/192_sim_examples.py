# 192: example panels for simulation 190: actual simulated haplotype data and how the region test called it
import os,numpy as np,pandas as pd
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/')
s=open(HERE+'190_sim_shapes.py').read()
exec(s[:s.index(chr(10)+'rows=[]'+chr(10))],globals())
LAST={}
_S=SIM
def SIM(L,f):
    L2,g=_S(L,f);nc=g.shape[1];w=min(10,nc);a=(nc-w)//2
    LAST.update(L=np.array(L2,float),y=np.nanmean(g[:,a:a+w],axis=1),w=w);return L2,g
ex=pd.read_csv(HERE+'outputs/run_2026-12-01/sim_example_loci.csv')
good,miss=int(ex.idx[0]),int(ex.idx[1])
specs=[(good,'indep','Independent'),(good,'graded_d0.40','Graded (shift 0.4)'),(good,'step_e1.0_q0.200','Step-off, full entry, 20% above'),(good,'step_e0.5_q0.200','Step-off, 50% entry, 20% above'),
       (good,'step_e1.0_q0.010','Rare tail, full entry, 1% above'),(good,'step_e1.0_q0.002','Rare tail, full entry, 0.2% above'),(miss,'step_e1.0_q0.200','Same step, CpG-sparse locus'),(miss,'graded_d0.40','Graded, CpG-sparse locus')]
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':7,'axes.labelsize':8,'axes.titlesize':7,'xtick.labelsize':7,'ytick.labelsize':7,'pdf.fonttype':42})
OI=dict(blue='#0072B2',orange='#E69F00',green='#009E73',verm='#D55E00')
fig,axs=plt.subplots(2,4,figsize=(7.4,4.2));out=[]
for k,(j,cn,title) in enumerate(specs):
    COND=[c for c in CONDS if c['name']==cn][0];CUR=j
    _bc.clear();_mc.clear()
    r,_=one(j);L=LAST['L'];y=LAST['y'];ax=axs.flat[k]
    ok=np.isfinite(y)&np.isfinite(L);L=L[ok];y=y[ok]
    ax.hexbin(np.log10(L),y,gridsize=28,mincnt=20,cmap='Greys',linewidths=0)
    qb=np.quantile(L,np.linspace(0,1,13));qb=np.unique(qb);idx=np.clip(np.searchsorted(qb,L,side='right')-1,0,len(qb)-2)
    xm=[np.log10(np.median(L[idx==i])) for i in range(len(qb)-1) if (idx==i).sum()>=20];ym=[np.mean(y[idx==i]) for i in range(len(qb)-1) if (idx==i).sum()>=20]
    ax.plot(xm,ym,'-o',color=OI['blue'],ms=2.5,lw=1.2)
    if COND['shape']=='step': ax.axvline(np.log10(np.quantile(L,1-COND['q'])),color=OI['verm'],ls='--',lw=0.8)
    called=bool(r.get('called')) if r else False
    ax.set_title(title+(chr(10)+'CALLED' if called else chr(10)+'not called'),fontsize=7,color=(OI['green'] if called else OI['verm']),loc='left')
    ax.set_ylim(0,1);ax.spines[['top','right']].set_visible(False)
    if k%4==0: ax.set_ylabel('flank block methylation')
    if k>=4: ax.set_xlabel('log10 allele length')
    out.append(dict(locus=j,cond=cn,called=called,n=int(len(L)),regA_n=r.get('regA_n') if r else None,regB_n=r.get('regB_n') if r else None))
fig.tight_layout();os.makedirs(HERE+'outputs/figs/supp',exist_ok=True)
fig.savefig(HERE+'outputs/figs/supp/supp_sim_examples.png',dpi=300);fig.savefig(HERE+'outputs/figs/supp/supp_sim_examples.pdf')
print(pd.DataFrame(out).to_string())
print('DONE',flush=True)
