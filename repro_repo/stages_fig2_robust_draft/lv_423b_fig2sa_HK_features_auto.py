# 269a Fig 2 H-K data: genomic feature enrichment of the final 230 vs the other variable repeats (11,258 minus final). Writes fig2lv_HK_features_INTERNAL.csv
import os,sys,numpy as np,pandas as pd
HERE=os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/repro_repo/stages_fig2_robust_draft/");sys.path.insert(0,HERE)
from config import IN,OUT
from scipy.stats import fisher_exact
C=HERE+"outputs/cpg_all/";D=HERE+"outputs/run_2026-12-01/"
t=pd.read_csv('/home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/repro_repo/stages_fig2_robust_draft/outputs/cpg_all/taxonomy_robustvar_INTERNAL.csv').merge(pd.read_csv('/home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/repro_repo/stages_fig2_robust_draft/outputs/cpg_all/ndistinct_robustvar_INTERNAL.csv')[["idx","nd"]],on="idx")
# background = all Fig 1 variable repeats (assessable step dropped 2026-12-06)
ass=t[(t.nd>=4)];_det=set(pd.read_csv(C+'fig2_rep_by_eta_loci_robustvar_INTERNAL.csv').idx.astype(int));_bd=[l.split(chr(9))[0] for l in open('/home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/repro_repo/stages_fig2_robust_draft/outputs/cpg_all/adv_plus_new.trgt.bed')];ass=ass[ass.idx.astype(int).isin(_det)&ass.idx.astype(int).map(lambda i:_bd[i] not in ('chrX','chrY','chrM'))];fin=pd.read_csv(C+"fig2_final_set_robustvar_INTERNAL.csv");assert len(ass)==len(_det) and fin.idx.isin(ass.idx).all()
bed=[l.rstrip().split("\t") for l in open('/home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/repro_repo/stages_fig2_robust_draft/outputs/cpg_all/adv_plus_new.trgt.bed')]
ann=pd.read_csv(OUT+"fig1/screened_locus_features_gencode.csv")
key=pd.Series(range(len(ann)),index=pd.MultiIndex.from_arrays([ann.chrom,ann.start_0based]))
key=key[~key.index.duplicated()]
def find(i):
    c,p=bed[i][0],int(bed[i][1])
    for o in (0,-1,1):
        v=key.get((c,p+o),-1)
        if v>=0:return v
    return -1
ix=np.array([find(int(i)) for i in ass.idx]);ok=ix>=0;print("annotated",int(ok.sum()),"of",len(ass))
a2=ann.iloc[np.where(ok,ix,0)].reset_index(drop=True)
reg=a2.GencodeGeneRegion.fillna("intergenic").replace({"CDS":"Exon","exon":"Exon","promoter":"Promoter","5' UTR":"5′ UTR","3' UTR":"3′ UTR","intron":"Intron","intergenic":"Intergenic"}).values
isl=(pd.to_numeric(a2.cpgi_distance_bp,errors="coerce").fillna(1e9).values<=0);prom=(reg=="Promoter")
F={e:(reg==e)&ok for e in ["Promoter","5′ UTR","Exon","Intron","3′ UTR","Intergenic"]};F["CpG island"]=isl&ok;F["Prom. + island"]=prom&isl&ok
g=ass.idx.isin(fin.idx).values;rows=[]
for k,x in F.items():
    A=int((g&x).sum());B=int((g&~x).sum());Cc=int((~g&x).sum());Dd=int((~g&~x).sum())
    o,p=fisher_exact([[A,B],[Cc,Dd]]);orr=(A+.5)*(Dd+.5)/((B+.5)*(Cc+.5));se=np.sqrt(1/(A+.5)+1/(B+.5)+1/(Cc+.5)+1/(Dd+.5))
    rows.append(dict(feature=k,n_group=int(g.sum()),k_group=A,pct_group=100*A/g.sum(),n_other=int((~g).sum()),k_other=Cc,pct_other=100*Cc/(~g).sum(),OR=orr,lo=np.exp(np.log(orr)-1.96*se),hi=np.exp(np.log(orr)+1.96*se),p=p))
R=pd.DataFrame(rows);R["q"]=np.minimum(1,R.p*len(R)/R.p.rank());R.to_csv(C+"fig2lv_HK_features_INTERNAL.csv",index=False);print(R.round(4).to_string(index=False))
