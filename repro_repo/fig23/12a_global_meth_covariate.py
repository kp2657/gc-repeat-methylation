import glob,os,numpy as np
o=os.path.expanduser("~/fig23_run_w300/out/")
S=np.zeros(11757);N=np.zeros(11757)
for f in sorted(glob.glob(o+"meth/*.npz")):
    z=np.load(f); M=z["M"]
    for i in range(M.shape[0]):
        m=M[i].astype(np.float32); ok=np.isfinite(m)
        S+=np.where(ok,m,0).sum(0); N+=ok.sum(0)
    print(os.path.basename(f),flush=True)
gm=S/np.maximum(N,1); gm[N==0]=np.nan
mu=np.nanmean(gm); sd=np.nanstd(gm); z=(gm-mu)/sd; z[~np.isfinite(z)]=0
np.save(o+"extra_cov_globalmeth.npy",z[:,None]); print("GMDONE",np.isfinite(gm).sum(),mu,sd)
