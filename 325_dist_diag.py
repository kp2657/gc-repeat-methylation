"""325: distributions of per-haplotype region-mean methylation vs length at Jadhav loci and negatives (diagnostic)."""
import numpy as np,pandas as pd,matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt
src=open("312_fig3_examples.py").read();src=src[:src.index("from matplotlib.colors")];exec(src)
en2=pd.read_csv(CA+"enrich135_all_INTERNAL.csv");rng2=np.random.default_rng(7);neg=[int(i) for i in rng2.choice(en2[(en2.bh>0.5)].idx.values,60,replace=False)]
LOC=[(6921,"C11orf80"),(7365,"DIP2B"),(6547,"DPYSL4"),(10318,"LINGO3"),(neg[0],"neg"),(neg[1],"neg")]
fig,ax=plt.subplots(2,6,figsize=(26,8))
for c,(j,nm) in enumerate(LOC):
    try:
        kc=K[K.idx==j];uh,up,f,hg,isal=matrix(j);ix,X,Y=b.build_XY(j);L={}
        for k,p in enumerate(ix):
            for h in (0,1): L[int(p)*2+h]=X[k,h]
        g=int(kc.grp.mode()[0]);kg=kc[kc.grp==g];cf=np.array([((kg.start.values<=u_)&(kg.end.values>=u_)).mean() for u_ in up]);inr=np.where(cf>=0.5)[0]
        if len(inr)<5:
            w5=np.convolve(cf,np.ones(5),"valid");s0=int(np.argmax(w5));inr=np.arange(s0,s0+5)
        inr=np.arange(inr.min(),inr.max()+1);obs=np.isfinite(f[:,inr]).mean(1);s=np.where(obs>=0.6,np.nanmean(f[:,inr],axis=1),np.nan)
        ln=np.array([L.get(int(h),np.nan) for h in uh]);ok=np.isfinite(s)&np.isfinite(ln)&(ln>0);s,ln,hh=s[ok],ln[ok],uh[ok]
        called=set((kc.person.astype(int)*2+kc.hap.astype(int)-1).tolist());isc=np.array([int(h) in called for h in hh])
        a=ax[0,c];a.scatter(ln[~isc],s[~isc],s=3,c="0.6",alpha=.25);a.scatter(ln[isc],s[isc],s=5,c="r",alpha=.6)
        q=np.quantile(ln,[.025,.975,.99]);a.axvline(q[0],ls=":");a.axvline(q[1],ls=":");a.axvline(q[2],c="k",ls="--");a.set_title("%s idx %d n%d called%d region CpG %d"%(nm,j,len(s),isc.sum(),len(inr)),fontsize=9);a.set_xlabel("allele length");a.set_ylabel("region-mean methylation")
        body=(ln>=q[0])&(ln<=q[1]);tail=ln>=q[2];bins=np.linspace(0,1,41);a=ax[1,c]
        a.hist(s[body],bins,density=True,alpha=.5,label="body %d"%body.sum());a.hist(s[tail],bins,density=True,alpha=.5,label="top1%% %d"%tail.sum());a.hist(s[isc],bins,density=True,histtype="step",color="r",label="route M called");a.legend(fontsize=7);a.set_xlabel("region-mean methylation")
        print(j,nm,"body q05/50/95",np.round(np.quantile(s[body],[.05,.5,.95]),2),"tail",np.round(np.quantile(s[tail],[.05,.5,.95]),2) if tail.sum() else "-","called",np.round(np.quantile(s[isc],[.05,.5,.95]),2) if isc.sum() else "-",flush=True)
    except Exception as e: print("ERR",j,repr(e)[:120],flush=True)
plt.tight_layout();plt.savefig(CA.replace("cpg_all","figs")+"dist_diag_INTERNAL.png",dpi=70);print("DONE")
