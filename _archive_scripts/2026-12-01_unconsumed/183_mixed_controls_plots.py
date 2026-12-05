# 183: how the mixed bucket and the 3 controls are fit. per-allele flank methylation (rm) vs length (repeat units),
# per-length mean+-sd, 25 Nov logistic fit on length-level means (shape rule), and the 182 switch-model mean curve.
import os,glob,pickle,numpy as np,pandas as pd,warnings
warnings.filterwarnings('ignore')
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
from scipy.optimize import least_squares
P=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/');O=P+'outputs/';R=O+'run_2026-12-01/';F=O+'figs/mixed_controls/';os.makedirs(F,exist_ok=True)
plt.rcParams.update({'font.size':7,'axes.titlesize':7,'axes.labelsize':7,'xtick.labelsize':7,'ytick.labelsize':7,'legend.fontsize':7,'pdf.fonttype':42})
bed=[l.rstrip().split(chr(9)) for l in open(P+'inputs/trgt_v2/adv12034.trgt.bed')]
def mlen(j): return len(bed[j][3].split('MOTIFS=')[1].split(';')[0].split(',')[0])
b=pd.read_csv(R+'locus_buckets_mix170h.csv').set_index('idx');ms=pd.read_csv(R+'mixture_shape_INTERNAL.csv').set_index('idx')
CTRL=[1409,10318,3658];MIX=[int(i) for i in b.index[b.bucket=='mixed'] if i not in CTRL]
want=set(CTRL)|set(MIX)
def sg(x): return 1/(1+np.exp(-np.clip(x,-30,30)))
def logi(p,x): return p[0]+(p[1]-p[0])*sg((x-p[2])/p[3])
D={}
for f in sorted(glob.glob(O+'cpg_all/mix170h_s*_alleles_INTERNAL.pkl')):
    d=pickle.load(open(f,'rb'))
    for j,dd in d.items():
        if j in want:
            u=np.round(np.asarray(dd['L'],float)/mlen(j));m=np.asarray(dd['rm'],float);k=np.isfinite(m)&(u>0);D[j]=(u[k],m[k])
BL,OR,GR='#0072B2','#D55E00','#8C8C8C'
def panel(ax,j,big=False):
    u,m=D[j];df=pd.DataFrame({'u':u,'m':m});g=df.groupby('u').m.agg(n='size',mean='mean',sd='std');g=g[g.n>3]
    rng=np.random.RandomState(0);ix=rng.choice(len(u),min(len(u),4000),replace=False)
    ax.scatter(u[ix]+rng.uniform(-.3,.3,len(ix)),m[ix],s=1.5,c=GR,alpha=.12,lw=0,rasterized=True)
    ax.errorbar(g.index,g['mean'],g['sd'],fmt='none',ecolor=BL,elinewidth=.5,alpha=.6)
    ax.scatter(g.index,g['mean'],s=np.clip(g.n**.5*1.2,3,22),c=BL,zorder=3,lw=0)
    sh=b.loc[j,'shape_cls'];txt=[]
    if len(g)>=6:
        x=g.index.values.astype(float);y=g['mean'].values
        try:
            r=least_squares(lambda p:logi(p,x)-y,[y[:3].mean(),y[-3:].mean(),np.median(x),max(1,(x.max()-x.min())/10)],bounds=([-1,-1,x.min(),.3],[2,2,x.max(),30]))
            xx=np.linspace(x.min(),x.max(),200);ax.plot(xx,logi(r.x,xx),c='k',lw=1,label='shape fit (25 Nov)')
        except Exception: pass
    if j in ms.index and bool(ms.loc[j,'ok']):
        s=ms.loc[j];xx=np.linspace(u.min(),u.max(),200);pi=s.pimax*sg((xx-s.c)/s.w)
        ax.plot(xx,s.mu0+(s.mu1-s.mu0)*pi,c=OR,lw=1,ls='--',label='switch model mean')
        ax.axhline(s.mu0,c=OR,lw=.4,ls=':');ax.axhline(s.mu1,c=OR,lw=.4,ls=':')
        txt.append('pi_max %.2f  dBIC %.0f'%(s.pimax,s.dBIC))
    else: txt.append('switch fit n/a')
    ch,st=bed[j][0],int(bed[j][1])
    ax.set_title('idx %d  %s:%.2fMb  motif %dbp\n%s | %s | %s'%(j,ch,st/1e6,mlen(j),b.loc[j,'bucket'],sh,txt[0]),loc='left')
    ax.set_xlim(max(0,u.min()-1),np.percentile(u,99.9)+3);ax.set_xlabel('repeat length (units)');ax.set_ylabel('flank methylation')
    for s_ in ('top','right'): ax.spines[s_].set_visible(False)
fig,axs=plt.subplots(1,3,figsize=(7.2,2.6))
for a,j in zip(axs,CTRL): panel(a,j)
axs[0].legend(frameon=False,loc='lower left');fig.tight_layout();fig.savefig(F+'controls.png',dpi=300);fig.savefig(F+'controls.pdf');plt.close(fig)
per=20
for pg in range(int(np.ceil(len(MIX)/per))):
    ch=MIX[pg*per:(pg+1)*per];fig,axs=plt.subplots(5,4,figsize=(7.2,9.0))
    for a,j in zip(axs.ravel(),ch): panel(a,j)
    for a in axs.ravel()[len(ch):]: a.axis('off')
    axs.ravel()[0].legend(frameon=False,loc='lower left');fig.tight_layout();fig.savefig(F+'mixed_p%d.png'%(pg+1),dpi=200);fig.savefig(F+'mixed_p%d.pdf'%(pg+1));plt.close(fig)
print('done',len(MIX),flush=True)
