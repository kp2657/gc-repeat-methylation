# 151b: GPD tail extrapolation of permutation P for floor loci. Input null151/<idx>.npy ([observed stat, null stats...]), stat = min hypergeometric sf (small = extreme).
import os,glob,sys,numpy as np,pandas as pd
from scipy.stats import genpareto
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/'); CA=HERE+'outputs/cpg_all/'
ND=sys.argv[1] if len(sys.argv)>1 else 'null151'
rows=[]
for f in sorted(glob.glob(CA+ND+'/*.npy')):
    j=int(os.path.basename(f)[:-4]); a=np.load(f); o=a[0]; nul=a[1:]; B=len(nul)
    x=-np.log10(np.clip(nul,1e-320,None)); xo=-np.log10(max(o,1e-320)); ge=int((x>=xo).sum()); pe=(ge+1)/(B+1)
    u=np.quantile(x,0.95); ex=x[x>u]-u; nex=len(ex)
    c,_,s=genpareto.fit(ex,floc=0); pg=(nex/B)*genpareto.sf(max(xo-u,0),c,loc=0,scale=s) if xo>u else pe
    rows.append((j,B,ge,pe,c,s,u,xo,max(pg,1e-300)))
d=pd.DataFrame(rows,columns=['idx','B','ge','p_emp','xi','scale','u','xobs','p_gpd']); d['p_final']=np.where(d['ge']>=10,d.p_emp,d.p_gpd)
d.to_csv(CA+'gpd_'+ND+'_INTERNAL.csv',index=False); print(d.round(4).to_string(max_colwidth=12))
