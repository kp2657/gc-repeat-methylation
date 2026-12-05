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
NEX=int(os.environ.get('NEX','2')); NR=60; FL=6
en=pd.read_csv(CA+'enrich141_all_INTERNAL.csv'); ef=pd.concat([pd.read_csv(f) for f in sorted(glob.glob(CA+'effect141_s*_INTERNAL.csv'))]).drop_duplicates('idx')
cl=pd.read_csv(CA+'susie138_classes_INTERNAL.csv')[['idx','pip_rep']]; ti=pd.read_csv(CA+'region_means141/targets_info_INTERNAL.csv')
d=en.merge(ef[['idx','lfc']],on='idx').merge(cl,on='idx',how='left').merge(ti[['idx','chrom','lo','hi','beta','ncpg']],on='idx')
d=d[d.idx!=6940]; d=d[(d.bh<0.05)&((d.pip_rep>0.95)|d.pip_rep.isna())&(d.ncpg>=5)].copy(); d['dir']=np.where(d.beta>0,'gain','loss')
d=d.sort_values(['pperm','lfc'],ascending=[True,False]); sel=pd.concat([d[d.dir=='gain'].head(NEX),d[d.dir=='loss'].head(NEX)]); sel.to_csv(CA+'fig3v12_B_examples_INTERNAL.csv',index=False); print(sel[['idx','chrom','lo','hi','dir','ncpg','pperm','lfc','pip_rep']].to_string())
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

LOC=[(3417,1),(6713,1),(5054,-1),(67,-1),(10896,1),(5012,-1)]
res=[]
for j,sg in LOC:
    uh,up,f,hg,isal=matrix(j)
    kk=K[K.idx==j]; kk=kk[(kk.dir==("gain" if sg>0 else "loss"))]
    cid=set((kk.person.astype(np.int64)*2+(kk.hap.astype(np.int64)-1)).tolist())
    called=np.array([int(h) in cid for h in uh])&isal
    opp=K[(K.idx==j)&(K.dir==("loss" if sg>0 else "gain"))]; oid=set((opp.person.astype(np.int64)*2+(opp.hap.astype(np.int64)-1)).tolist())
    oppm=np.array([int(h) in oid for h in uh])&isal
    ref=isal&~called&~oppm
    med=np.nanmedian(f[ref],axis=0); mc=np.nanmean(f[called],axis=0)
    cols=np.where(sg*(mc-med)>=0.3)[0]
    if len(cols)<3: print(j,'no region'); continue
    rm=np.nanmean(f[:,cols],axis=1); nv=np.isfinite(rm)
    cv=sg*rm[called&nv]; rv=sg*rm[ref&nv]
    thr=np.nanpercentile(cv,10)
    leak=int((rv>=thr).sum())
    def runlen(v):
        x=sg*(v[cols]-med[cols])>=0.3; best=cur=0
        for t in x:
            cur=cur+1 if t else 0; best=max(best,cur)
        return best
    rl=np.array([runlen(f[i]) if nv[i] else 0 for i in range(len(uh))])
    runlike=int(((rl>=5)&ref&nv).sum())
    # AUC called vs reference on region mean
    from scipy.stats import mannwhitneyu
    u=mannwhitneyu(cv,rv).statistic/(len(cv)*len(rv))
    print('LOCUS',j,'dir',sg,'region CpGs',len(cols),'called',len(cv),'ref',len(rv),'opp excluded',int(oppm.sum()),'| ref alleles at/above called 10th pct',leak,'(%.2f%%)'%(100*leak/len(rv)),'| ref with run at least 5 shifted',runlike,'| AUC %.3f'%u,'| called p10 %.2f ref median %.2f'%(sg*thr,float(np.nanmedian(rv)*sg)),flush=True)
