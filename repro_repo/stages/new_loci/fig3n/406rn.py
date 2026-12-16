"""406: de novo windows = best of 3 fixed candidate rules (tail-count max-sum, tail-count normalized, mean-shift normalized), each scored by the 4-quantile caller; whole procedure redone on length-permuted copies (within ancestry)."""
import sys,os,glob,warnings,time;warnings.filterwarnings("ignore")
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");os.chdir(HERE)
s=open('/home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pilot/scripts/fig3n/404rn.py').read();exec(s[:s.index("def run(f,up,hl):")])
def norm_window(z,up):
    br=np.where(np.diff(up)>GAP)[0]+1;st=np.r_[0,br];en=np.r_[br,len(z)];best=(0,None)
    for a,b2 in zip(st,en):
        m=b2-a
        if m<MINW:continue
        cs=np.r_[0,np.cumsum(z[a:b2])]
        for w in range(MINW,m+1):
            v=(cs[w:]-cs[:-w])/np.sqrt(w);i=int(np.argmax(v))
            if v[i]>best[0]:best=(float(v[i]),(a+i,a+i+w-1))
    return best
def tailz(f,isC,isR,q=0.99):
    fc=f[isC];fr=f[isR];n=int(isR.sum());thr=np.nanquantile(fc,q,axis=0);k=np.nansum(fr>thr,axis=0);return (k-n*(1-q))/np.sqrt(n*(1-q)*q)
def run(f,up,hl):
    st=sets(hl)
    if st is None:return None
    isC,isR=st
    if isR.sum()<1:return None
    zm=zscores(f,isC,isR);zt=tailz(f,isC,isR)
    cands=[("tailsum",best_window(zt,up)[1]),("tailnorm",norm_window(zt,up)[1]),("meannorm",norm_window(zm,up)[1])]
    best=dict(stat=0.0,w=None,rule=None)
    for nm,w in cands:
        if w is None:continue
        hm=np.nanmean(f[:,w[0]:w[1]+1],axis=1);pc,q,k,e,praw=caller(hm,isC,isR);sc=-np.log10(max(praw,1e-300))
        if sc>best["stat"]:best=dict(stat=sc,w=w,rule=nm,q=q,k=k,exp=e,nR=int(isR.sum()),pcall=pc)
    return best
rng=np.random.default_rng(15);rows=[];t0=time.time()
for _,r in J.iterrows():
    j=int(r.idx)
    try:
        up,hl,A,G,Ll,f=prep3(j);hl=np.asarray(hl,float);o=run(f,up,hl)
        if o is None:print(j,r.gene,"skip",flush=True);continue
        grp=[np.where(np.asarray(A)==a)[0] for a in np.unique(np.asarray(A))]
        null=[]
        for _bi in range(NPERM):
            hp=hl.copy()
            for g in grp:hp[g]=rng.permutation(hl[g])
            oo=run(f,up,hp);null.append(oo["stat"] if oo else 0.0)
        null=np.array(null);pp=(1+np.sum(null>=o["stat"]))/(1+NPERM)
        ps=[(1+np.sum(np.delete(null,i)>=null[i]))/NPERM for i in range(20)]
        row=dict(idx=j,gene=r.gene,conf=int(r.gene in conf),pperm=round(pp,4),stat=round(o["stat"],2),null_max=round(float(null.max()),2),null_med=round(float(np.median(null)),2),rule=o.get("rule"),ncpg=(o["w"][1]-o["w"][0]+1) if o["w"] else 0,q=o.get("q"),k=o.get("k"),exp=round(o.get("exp",0),2),nR=o.get("nR"),pseudo_lt05=round(float(np.mean(np.array(ps)<0.05)),2),sec=int(time.time()-t0))
        rows.append(row);print(row,flush=True);pd.DataFrame(rows).to_csv(CA+"proto406_INTERNAL.csv",index=False)
    except Exception as e:print(j,r.gene,"ERR",repr(e)[:150],flush=True)
print("done",flush=True)
