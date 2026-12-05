# 195: example panels of the four simulated classes (Fig 2 style: level means; Fig 3 style: flank profile long/affected vs rest) with the region call
import os,glob,numpy as np,pandas as pd
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/');O=HERE+'outputs/'
d=pd.concat([pd.read_csv(f) for f in glob.glob(O+'cpg_all/sim194_s*_INTERNAL.csv')]);d['called']=d['called'].fillna(0).astype(float)
W=d[d.feas==True].pivot_table(index='idx',columns='cond',values='called')
nl=d[d.cond=='indep'].set_index('idx')[['nlen','ncpg_flank','nhap']]
need=['step_d0.25','graded_d0.25','outlier_d0.5_e1.0']
ok=W.dropna(subset=need).copy()
ok['score']=ok[need].sum(axis=1)-ok['indep']*5
ok=ok.loc[[i for i in ok.index if nl.loc[i,'nlen']>=8 and nl.loc[i,'ncpg_flank']>=40]]
ok=ok.sort_values(['score','outlier_d0.5_e1.0'],ascending=False)
print(ok.head(5)[need+['indep','score']].to_string(),flush=True)
j0=int(ok.index[0]);print('locus',j0,len(ok),flush=True)
os.environ['LOCI']=str(j0);os.environ['NULLSEED']='1'
s=open(HERE+'194_sim_realistic4.py').read()
exec(s[:s.index(chr(10)+'rows=[]'+chr(10))],globals())
CAPD={}
_S=SIM
def SIM(L,f):
    L2,g=_S(L,f);aff=np.any(np.abs(np.nan_to_num(g)-np.nan_to_num(f))>1e-9,axis=1)
    CAPD.update(L=np.array(L2,float),g=g,aff=aff,f=f);return L2,g
X_rl=int(bed[j0][2])-int(bed[j0][1])
X_uh,X_up,X_f_,X_hg,X_isal=matrix(j0);X_cs=((X_up>=-1000)&(X_up<=X_rl+1000))&((X_up<0)|(X_up>X_rl));X_pos=np.where(X_up[X_cs]<0,X_up[X_cs],X_up[X_cs]-X_rl)
specs=[('Step-off (step 0.25)','step_d0.25'),('Graded (shift 0.25)','graded_d0.25'),('Outlier (long tail, shift 0.5)','outlier_d0.5_e1.0'),('Independent (permuted lengths)','indep')]
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':7,'axes.labelsize':8,'axes.titlesize':7.5,'xtick.labelsize':7,'ytick.labelsize':7,'pdf.fonttype':42})
OI=['#0072B2','#E69F00','#CC79A7','#8C8C8C'];GOLD='#A65E00'
fig,axs=plt.subplots(2,4,figsize=(7.6,4.2));info=[]
for k,(title,cn) in enumerate(specs):
    COND=[c for c in CONDS if c['name']==cn][0];CUR=j0;_bc.clear();_mc.clear();CAPD.clear()
    r,_=one(j0);L=CAPD['L'];g=CAPD['g'];aff=CAPD['aff']
    nc=g.shape[1];w=15 if COND['cls']=='outlier' else 10;w=min(w,nc);a=(nc-w)//2
    y=np.nanmean(g[:,a:a+w],axis=1);ok_=np.isfinite(y)&np.isfinite(L);Lk=L[ok_];yk=y[ok_]
    u=np.unique(np.round(Lk));rows=[]
    cur=[]
    for x in u:
        cur.append(x)
        X_m=np.isin(np.round(Lk),cur)
        if X_m.sum()>=20: rows.append((np.median(Lk[X_m]),yk[X_m].mean(),X_m.sum()));cur=[]
    if cur and rows:
        X_m=np.isin(np.round(Lk),cur+[rows[-1][0]]) ;
    ax=axs[0,k];xs=[r_[0] for r_ in rows];ms=[r_[1] for r_ in rows];ns=[r_[2] for r_ in rows]
    ax.scatter(xs,ms,s=[4+10*np.sqrt(n/max(ns)) for n in ns],color=OI[k],lw=0);ax.plot(xs,ms,color=OI[k],lw=0.6,alpha=0.5)
    ax.set_xscale('log');ax.set_title(title+chr(10)+('region CALLED' if r and r.get('called') else 'not called'),loc='left',fontsize=7,color=('#009E73' if r and r.get('called') else '#D55E00'))
    ax.set_xlabel('allele length (log)');ax.spines[['top','right']].set_visible(False)
    if k==0: ax.set_ylabel('block methylation, level mean')
    grp=aff if (COND['cls'] in ('step','outlier') and aff.sum()>=20) else (L>=np.quantile(L,0.8))
    if COND['cls']=='outlier': grp=aff if aff.sum()>=3 else grp
    gc=g[:,:][:, :]
    gfull=g
    gg=gfull[grp];gr=gfull[~grp]
    mA=np.where(np.isfinite(gg).sum(0)>=min(20,max(3,grp.sum())),np.nanmean(gg,axis=0),np.nan);mR=np.where(np.isfinite(gr).sum(0)>=20,np.nanmean(gr,axis=0),np.nan)
    ax2=axs[1,k];ax2.plot(X_pos,mR,color='#808080',lw=0.8);ax2.plot(X_pos,mA,color=GOLD,lw=1.1);ax2.axvline(0,color='k',lw=0.5,ls=':')
    ax2.set_ylim(0,1);ax2.set_xlabel('position from repeat (bp)');ax2.spines[['top','right']].set_visible(False)
    if k==0: ax2.set_ylabel('flank CpG methylation')
    ax2.set_title(('simulated carriers (n=%d)'%grp.sum()) if COND['cls']=='outlier' else ('longest 20pct / above switch (n=%d)'%grp.sum()),loc='left',fontsize=6.5)
    info.append((cn,int(grp.sum()),bool(r and r.get('called'))))
[a_.remove() for a_ in axs[1]];fig.set_size_inches(7.6,2.5);fig.tight_layout();os.makedirs(O+'figs/supp',exist_ok=True)
fig.savefig(O+'figs/supp/supp_sim4_examples.png',dpi=300);fig.savefig(O+'figs/supp/supp_sim4_examples.pdf');print(info,'DONE',flush=True)
