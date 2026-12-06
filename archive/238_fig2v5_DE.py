import sys,os;sys.path.insert(0,os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline'));import fontguard
import numpy as np,pandas as pd,matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
D=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/');os.chdir(D);sys.path.insert(0,D)
from config import OUT
F=OUT+'figs/'
G=['afr','amr','eas','eur','sas']
PASS,FAIL='#D55E00','#B3B3B3'
d=pd.read_csv(OUT+'cpg_all/ancslope_meta_INTERNAL.csv')
det=set(pd.read_csv(D+'outputs/run_2026-12-01/fig2_detected_INTERNAL.csv').idx); REP=set(pd.read_csv(D+'outputs/run_2026-12-01/fig2_replicated_INTERNAL.csv').idx)
ds=pd.read_csv(D+'outputs/run_2026-12-01/fig2_discovery_sign_INTERNAL.csv').set_index('idx').dsign
d=d[d.idx.isin(det)].copy(); d['sg']=ds.reindex(d.idx).values; d['rep']=d.idx.isin(REP)
def vol(a,x,z,ps,thr=1.96):
    z=np.clip(np.asarray(z,float),1e-2,None); x=np.asarray(x,float)
    a.scatter(x[~ps],z[~ps],s=1.5,color=FAIL,lw=0,alpha=.6,rasterized=True)
    a.scatter(x[ps],z[ps],s=1.5,color=PASS,lw=0,alpha=.6,rasterized=True)
    a.axhline(thr,color='0.3',lw=.6,ls='--'); a.axvline(0,color='0.6',lw=.5); a.set_yscale('log')
    for sp in ('top','right'):a.spines[sp].set_visible(False)
fig=plt.figure(figsize=(3.7,3.0)); sb=fig.add_gridspec(2,3,hspace=0.6,wspace=0.2); bax=[]
for i,g in enumerate(G):
    a=fig.add_subplot(sb[i//3,i%3],sharex=bax[0] if bax else None,sharey=bax[0] if bax else None); bax.append(a)
    t=d[np.isfinite(d['beta_'+g])&(d['se_'+g]>0)]
    x=t['beta_'+g]*t.sg; z=(t['beta_'+g]/t['se_'+g]).abs(); ps=((x/(t['se_'+g]))>1.96).values
    vol(a,x,z,ps); a.set_title('%s (%s of %s)'%(g.upper(),format(int(ps.sum()),','),format(len(t),',')),loc='left',fontsize=7)
    if i in (0,3):a.set_ylabel('|z|')
    else:a.tick_params(labelleft=False)
    if i>=2:a.set_xlabel('Slope')
    else:a.tick_params(labelbottom=False)
    a.set_xlim(-1.2,1.2); a.set_ylim(.1,300)
lg=fig.add_subplot(sb[1,2]); lg.axis('off')
lg.scatter([],[],s=8,color=PASS,label='replicates'); lg.scatter([],[],s=8,color=FAIL,label='does not')
lg.legend(loc='center left',frameon=False,fontsize=7,handletextpad=.2)
fig.savefig(F+'fig2v5_D.png',dpi=300,bbox_inches='tight')
fig=plt.figure(figsize=(3.7,3.0)); a=fig.add_subplot(111)
t=d[np.isfinite(d.beta_meta)&(d.se_meta>0)&(d.n_groups>=2)]
x=t.beta_meta*t.sg; z=(t.beta_meta/t.se_meta).abs(); ps=t.rep.values
vol(a,x,z,ps); a.set_xlim(-1.2,1.2); a.set_ylim(.1,300)
a.set_xlabel('Slope of region methylation on length rank, discovery direction (meta-analysis)'); a.set_ylabel('|z|')
a.text(.98,.02,'%s of %s testable loci replicate'%(format(int(ps.sum()),','),format(len(t),',')),transform=a.transAxes,ha='right',va='bottom',fontsize=7)
fig.savefig(F+'fig2v5_E.png',dpi=300,bbox_inches='tight'); print('DE saved',int(ps.sum()),len(t))
