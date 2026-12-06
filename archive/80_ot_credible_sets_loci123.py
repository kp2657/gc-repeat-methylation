# 80: Open Targets 25.09 credible sets (disease GWAS) with lead variant within +-500 kb of each of the 123 loci of interest.
# Inputs: outputs/fig1/loci123.csv (idx,cls,dir,chrom,s,e,motif); ~/ot2509/credible_set, ~/ot2509/study (EBI FTP). Output: outputs/fig1/ot_credible_sets_loci123.csv
import os,glob,numpy as np,pandas as pd,pyarrow.parquet as pq
P=os.path.dirname(os.path.abspath(__file__))+"/"; O=P+"outputs/fig1/"; D=os.path.expanduser("~/ot2509/"); WIN=500000
L=pd.read_csv(O+"loci123.csv"); L["chr"]=L.chrom.str.replace("chr","")
cols=["studyLocusId","studyId","variantId","chromosome","position","beta","pValueMantissa","pValueExponent","studyType","finemappingMethod","confidence","credibleSetlog10BF"]
cs=pd.concat([pq.read_table(f,columns=cols).to_pandas() for f in sorted(glob.glob(D+"credible_set/*.parquet"))],ignore_index=True)
print("credible sets",len(cs),cs.studyType.value_counts().to_dict())
st=pd.concat([pq.read_table(f,columns=["studyId","traitFromSource","diseaseIds","nCases","nControls","nSamples","cohorts","publicationFirstAuthor","pubmedId"]).to_pandas() for f in sorted(glob.glob(D+"study/*.parquet"))],ignore_index=True).drop_duplicates("studyId")
out=[]
for r in L.itertuples():
    c=cs[(cs.chromosome==r.chr)&(cs.position>=r.s-WIN)&(cs.position<=r.e+WIN)].copy()
    c["idx"]=r.idx; c["dist"]=np.where(c.position<r.s,c.position-r.s,np.where(c.position>r.e,c.position-r.e,0)); out.append(c)
X=pd.concat(out,ignore_index=True).merge(st,on="studyId",how="left")
X["p"]=X.pValueMantissa*10.0**X.pValueExponent
# disease = case-control GWAS with a mapped disease ID (excludes quantitative traits such as height, weight)
X["disease"]=(X.studyType=="gwas")&X.diseaseIds.notna()&(X.nCases.fillna(0)>0)&(X.nControls.fillna(0)>0)
X.to_csv(O+"ot_credible_sets_loci123.csv",index=False)
G=X[X.studyType=="gwas"]
print("disease rows",int(X.disease.sum()),"loci",X[X.disease].idx.nunique());print("rows",len(X),"gwas rows",len(G),"loci with any gwas credible set",G.idx.nunique(),"loci with any cs",X.idx.nunique())
print(X.studyType.value_counts().to_dict())
