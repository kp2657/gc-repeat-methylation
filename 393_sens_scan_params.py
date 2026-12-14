"""393: sensitivity of the hap5 observed scan statistic to PEN/ZC/KFRAC on the Jadhav control loci (no permutations)."""
import sys,os,itertools
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");os.chdir(HERE);sys.argv=["x","0","16"]
src=open("372_hap_scan_kext.py").read();src=src[:src.index("def dyn")];exec(src)
CA="outputs/cpg_all/"
J=pd.read_csv(CA+"jadhav_route_M_check_INTERNAL.csv");J=J[J.idx.notna()].copy();J["idx"]=J.idx.astype(int)
rows=[]
for _,r in J.drop_duplicates("idx").iterrows():
    j=int(r.idx);rng=np.random.default_rng(j);up,Lp,A,G,Ll=prep3(j);Rg=rankmat(G);Rl=rankmat(Ll);N=len(Lp)
    kmax=int(min(0.05*N,max(110,4*float(kun.get(j,0)))));Ls=np.sort(np.asarray(Lp,float))[::-1];d_=Ls[:-1]-Ls[1:];kk=np.where(d_>0)[0]+1;kk=kk[(kk>=5)&(kk<=kmax)];kk=kk[np.argsort(-d_[kk-1])[:25]]
    for pen,zc,kf in itertools.product([0,0.5,1.0,1.5],[1.0,1.5],[0.05,0.10]):
        PEN=pen;ZC=zc;KFRAC=kf
        km=int(min(kf*N,max(110,4*float(kun.get(j,0)))))
        KGRID=sorted(set(k for k in DENSE if 5<=k<=km)|set(int(x) for x in kk if x<=km)|set(k for k in (7,10,15,20,30,50,75,110) if k<=km))
        g=stat(Lp,Rg,up,rng,KGRID);l=stat(Lp,Rl,up,rng,KGRID)
        rows.append(dict(idx=j,gene=r.gene,pen=pen,zc=zc,kfrac=kf,gain_s=round(g[0],2),gain_k=g[1],loss_s=round(l[0],2),loss_k=l[1]))
    print(j,r.gene,flush=True)
pd.DataFrame(rows).to_csv(CA+"sens393_INTERNAL.csv",index=False);print("done")
