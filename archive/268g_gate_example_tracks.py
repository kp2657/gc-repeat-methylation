# 268g example tracks for gated vs rejected promoted alleles (INTERNAL: haplotype-level; do not export)
import os,numpy as np,matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt
D=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/");CA=D+"outputs/cpg_all/"
loci=[1410,2304,4204];fig,ax=plt.subplots(len(loci),4,figsize=(11,2.1*len(loci)),sharey=True)
T=[("f_called","called (seed)","#D55E00"),("f_gate","promoted, passes gate","#0072B2"),("f_rej","promoted, fails gate","#E69F00"),("f_ref","reference","#888888")]
for r,j in enumerate(loci):
    z=np.load(CA+"hmm_gate_examples_%d_INTERNAL.npz"%j);x=np.arange(len(z["pos"]))
    for c,(k,t,col) in enumerate(T):
        a=ax[r,c];a.plot(x,z["p0c"],color="black",lw=1.2,ls="--")
        for row in z[k]:a.plot(x,row,color=col,lw=0.8,alpha=0.85)
        a.set_ylim(0,1);a.tick_params(labelsize=7)
        if r==0:a.set_title(t,fontsize=8,color=col)
        if c==0:a.set_ylabel("locus %d\nCpG methylation"%j,fontsize=7)
        if r==len(loci)-1:a.set_xlabel("CpG index in call window +-5",fontsize=7)
fig.tight_layout();fig.savefig(D+"outputs/figs/hmm_gate_examples_INTERNAL.png",dpi=150);print("saved")
