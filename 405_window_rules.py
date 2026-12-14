"""405: head-to-head window rules on confirmed Jadhav loci, observed statistic only: (a) hap5 window, (b) max-sum of mean-shift z (404), (c) normalized sum/sqrt(w), (d) tail-score max-sum, (e) tail-score normalized."""
import sys,os,glob,warnings;warnings.filterwarnings("ignore")
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");os.chdir(HERE)
s=open("404_denovo_dynamic.py").read();exec(s[:s.index("rng=np.random.default_rng(14)")])
H=pd.concat([pd.read_csv(f) for f in glob.glob(CA+"hap5_s*_INTERNAL.csv")]).drop_duplicates("idx").set_index("idx")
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
def evalw(f,isC,isR,w):
    if w is None:return (0.0,None,0,0.0,0)
    hm=np.nanmean(f[:,w[0]:w[1]+1],axis=1);pc,q,k,e,praw=caller(hm,isC,isR);return (round(-np.log10(max(praw,1e-300)),2),q,k,round(e,2),w[1]-w[0]+1)
for _,r in J[J.gene.isin(conf)].iterrows():
    j=int(r.idx)
    try:
        up,hl,A,G,Ll,f=prep3(j);hl=np.asarray(hl,float);st=sets(hl)
        if st is None:continue
        isC,isR=st;zm=zscores(f,isC,isR);zt=tailz(f,isC,isR)
        out={}
        if j in H.index and not pd.isna(H.loc[j].get("gain_rs")):
            rg=np.where((up>=H.loc[j].gain_rs)&(up<=H.loc[j].gain_re))[0];out["a_hap5"]=evalw(f,isC,isR,(rg[0],rg[-1]) if len(rg) else None)
        out["b_sum"]=evalw(f,isC,isR,best_window(zm,up)[1]);out["c_norm"]=evalw(f,isC,isR,norm_window(zm,up)[1])
        out["d_tailsum"]=evalw(f,isC,isR,best_window(zt,up)[1]);out["e_tailnorm"]=evalw(f,isC,isR,norm_window(zt,up)[1])
        print(j,r.gene,"nR",int(isR.sum()),out,flush=True)
    except Exception as e:print(j,r.gene,"ERR",repr(e)[:120],flush=True)
print("done",flush=True)
