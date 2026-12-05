# 11: reporting for the paired graded test: funnel (effect vs SE), QQ stratified by number of het pairs, between-locus effect scale tau by stratum, and a threshold test (H0: |effect| <= delta) in place of the test against zero.
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__))+"/"; sys.path.insert(0,HERE); from config import OUT
import numpy as np,pandas as pd,matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats
from figlib import *
SKY="#56B4E9"; BLUE="#0072B2"; GRN="#009E73"; VER="#D55E00"; PUR="#CC79A7"; GRY="#999999"; BLK="#000000"
c=pd.read_csv(OUT+"fig1/graded_calibrated.csv"); n=c.het_n.values.astype(float); S=c.het_sum_dm.values; S2=c.het_sum_dm2.values
mu0=np.median(S/n); se=np.sqrt(S2-2*mu0*S+n*mu0**2)/n; eff=S/n-mu0; zc=eff/se
print("mu0 %.5f | max abs diff z vs 08: %.2e | max abs diff eff: %.2e"%(mu0,np.abs(zc-c.z.values).max(),np.abs(eff-c.eff.values).max()))
c["se"]=se; c["eff2"]=eff; lam=lambda x: float(np.median(x**2)/0.4549)
bins=[50,100,300,1000,3000,1e9]; lab=["50-100","100-300","300-1k","1k-3k",">3k"]; c["bin"]=pd.cut(c.het_n,bins,labels=lab,right=False)
def tau(e,s): v=np.mean(e**2)-np.mean(s**2); return np.sqrt(max(v,0))
rng=np.random.default_rng(1); trow=[]
for b in lab:
    m=(c.bin==b).values; e=eff[m]; s=se[m]; bt=[tau(e[i],s[i]) for i in (rng.integers(0,len(e),len(e)) for _ in range(300))]
    trow.append((b,m.sum(),np.median(s),tau(e,s),np.percentile(bt,2.5),np.percentile(bt,97.5),lam(zc[m]))); print("%-7s loci %4d | median SE %.4f | tau %.4f (%.4f-%.4f) | lambda %.2f"%trow[-1])
print("pooled tau %.4f ; rms effect %.4f ; rms SE %.4f"%(tau(eff,se),np.sqrt(np.mean(eff**2)),np.sqrt(np.mean(se**2))))
def bh(p):
    o=np.argsort(p); r=np.empty(len(p)); r[o]=np.arange(1,len(p)+1); q=np.minimum.accumulate((p[o]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]; out=np.empty(len(p)); out[o]=np.minimum(q,1); return out
res={}
for d in (0.0,0.01,0.02,0.05):
    z=(np.abs(eff)-d)/se; p=stats.norm.sf(z); q=bh(p); res[d]=q; c["q_d%03d"%int(d*100)]=q; print("delta %.2f: loci q<.05 %d (positive %d, negative %d)"%(d,(q<.05).sum(),((q<.05)&(eff>0)).sum(),((q<.05)&(eff<0)).sum()))
# split-half replication of threshold calls (A discovery, B held out)
nA=c.het_n_A.values.astype(float); nB=c.het_n_B.values.astype(float); eA=c.het_sum_dm_A.values/nA-mu0; eB=c.het_sum_dm_B.values/nB-mu0; sA=np.sqrt(c.het_sum_dm2_A.values-2*mu0*c.het_sum_dm_A.values+nA*mu0**2)/nA
for d in (0.01,0.02):
    q=bh(stats.norm.sf((np.abs(eA)-d)/sA)); k=q<.05; print("split-half delta %.2f: A calls %d | same sign in B %.3f | |eff_B|>=delta %.3f | |eff_B|>=delta/2 %.3f"%(d,k.sum(),(np.sign(eA[k])==np.sign(eB[k])).mean(),(np.abs(eB[k])>=d).mean(),(np.abs(eB[k])>=d/2).mean()))
fig=plt.figure(figsize=(7.4,6.4)); gs=fig.add_gridspec(2,2,hspace=0.5,wspace=0.42,left=0.1,right=0.98,top=0.955,bottom=0.09)
a=fig.add_subplot(gs[0,0]); call=res[0.02]<.05; a.scatter(eff[~call],se[~call],s=3,c=GRY,lw=0,alpha=0.6,rasterized=True); a.scatter(eff[call],se[call],s=4,c=BLUE,lw=0,rasterized=True)
ys=np.logspace(np.log10(se.min()),np.log10(se.max()),50); a.plot(1.96*ys,ys,color=BLK,lw=0.5); a.plot(-1.96*ys,ys,color=BLK,lw=0.5)
for x in (-0.02,0.02): a.axvline(x,color=BLK,lw=0.5,ls="--")
a.set_yscale("log"); a.invert_yaxis(); a.set_xlim(-0.12,0.12); a.set_xlabel("Adjusted effect (longer minus shorter)"); a.set_ylabel("Standard error (log, precise at top)"); a.set_title("Effect vs precision; lines, 1.96 SE",loc="left",fontsize=8)
b=fig.add_subplot(gs[0,1]); cols=[SKY,BLUE,GRN,VER,PUR]
for k,bn in enumerate(lab):
    z2=np.sort(zc[(c.bin==bn).values]**2); ex=stats.chi2.ppf((np.arange(1,len(z2)+1)-0.5)/len(z2),1); b.plot(ex,z2,color=cols[k],lw=1,label=bn)
mx=60; b.plot([0,mx],[0,mx],color=BLK,lw=0.5); b.set_xlim(0,12); b.set_ylim(0,60); b.set_xlabel("Expected z-squared"); b.set_ylabel("Observed z-squared"); b.set_title("QQ by het pairs per locus",loc="left",fontsize=8); b.legend(frameon=False,loc="lower right",title="pairs",title_fontsize=7)
t=pd.DataFrame(trow,columns=["bin","n","se","tau","lo","hi","lam"]); d_=fig.add_subplot(gs[1,0]); x=np.arange(len(lab)); d_.errorbar(x,t.tau,yerr=[t.tau-t.lo,t.hi-t.tau],fmt="o",color=BLUE,ms=4,capsize=2,lw=0.8); d_.plot(x,t.se,"s",color=GRY,ms=4)
d_.set_xticks(x); d_.set_xticklabels(lab); d_.set_xlabel("Het pairs per locus"); d_.set_ylabel("Blue, tau; grey, median SE"); d_.set_title("True-effect scale vs precision",loc="left",fontsize=8)
e_=fig.add_subplot(gs[1,1]); labs=["q<.05\nvs 0","vs 0.01","vs 0.02","vs 0.05"]; vals=[int((res[0.0]<.05).sum()),int((res[0.01]<.05).sum()),int((res[0.02]<.05).sum()),int((res[0.05]<.05).sum())]
e_.bar(range(4),vals,color=[GRY,SKY,BLUE,BLUE],lw=0); e_.set_xticks(range(4)); e_.set_xticklabels(labs); e_.set_ylabel("Loci called"); e_.set_title("Test of |effect| above a threshold",loc="left",fontsize=8)
for xx,v in zip(range(4),vals): e_.text(xx,v+max(vals)*0.02,str(v),ha="center",va="bottom",fontsize=7)
e_.set_ylim(0,max(vals)*1.12)
for L,xx,yy in (("A",0.005,0.975),("B",0.52,0.975),("C",0.005,0.49),("D",0.52,0.49)): fig.text(xx,yy,L,fontsize=10,fontweight="bold")
fig.savefig(OUT+"figs/figS_graded_reporting.png",dpi=300); fig.savefig(OUT+"figs/figS_graded_reporting.pdf")
c.drop(columns=["bin"]).to_csv(OUT+"fig1/graded_threshold_test.csv",index=False); print("done")