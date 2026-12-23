"""16_features.py: genomic-element and motif enrichment of the final loci vs the other tested loci (Fig 2 / Fig 3 bottom row).
Env: F23_FINAL (final_loci.csv from stage 14), F23_TABLE (locus_table.csv from 12d), F23_FEAT (out dir), F23_FG (column that defines the foreground, default confirmed).
Inputs (registered): locus_table_ml2.tsv (motif), fig1 locus_catalog_features.csv + locus_annotation_dist.csv (written by Fig 1 stages 02c/02b2 into ~/fig1_run/out/fig1/).
Foreground = loci with F23_FG true; background = all other tested loci (status ok). Fisher exact, BH over all features. Counts <= 20 are masked in the exported tables."""
import os,sys,numpy as np,pandas as pd
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE+"/../config")
from config_inputs import W
FIN=os.environ["F23_FINAL"]; TAB=os.environ["F23_TABLE"]; OUT=os.environ["F23_FEAT"]; FG=os.environ.get("F23_FG","confirmed")
F1=os.environ.get("F23_FIG1_OUT",os.path.expanduser("~/fig1_run/out/fig1/"))
os.makedirs(OUT,exist_ok=True)
lt=pd.read_csv(W+"pilot/universe_ml2_inputs/locus_table_ml2.tsv",sep="\t")
cat=pd.read_csv(F1+"locus_catalog_features.csv"); ann=pd.read_csv(F1+"locus_annotation_dist.csv").drop_duplicates(["chrom","start_0based","end_1based"])
m=lt.merge(cat[["LocusId","GencodeGeneRegion"]],on="LocusId",how="left").merge(ann,on=["chrom","start_0based","end_1based"],how="left").rename(columns={"new_index":"bed_idx"})
BG=os.environ.get("F23_BG")  # optional csv with bed_idx: background universe (Fig 3: outlier loci with a shared-rule window)
tab=pd.read_csv(TAB)
tested=pd.read_csv(BG).bed_idx.astype(int) if BG else tab[tab.status=="ok"].bed_idx.astype(int)
fg=set()
for fp in FIN.split(","):
    fin=pd.read_csv(fp); fg|=set(fin[fin[FG].astype(bool)].bed_idx.astype(int)) if FG in fin.columns else set(fin.bed_idx.astype(int))
d=m[m.bed_idx.isin(tested)].copy(); y=d.bed_idx.isin(fg).values
print("tested",len(d),"foreground",int(y.sum()))
feat={}
for g in ["intron","5' UTR","3' UTR","CDS","exon","promoter","intergenic"]: feat[("Genomic element",g)]=(d.GencodeGeneRegion==g).values
feat[("CpG island","intersecting")]=(d.cpgi_distance_bp==0).values
feat[("CpG island","within 1 kb")]=(d.cpgi_distance_bp<=1000).values
feat[("TSS","within 1 kb")]=(d.TSS_dist<=1000).values
cm=np.array(["CG" in (s+s) for s in d.CanonicalMotif.fillna("")]); feat[("Motif","contains CpG")]=cm; feat[("Motif","contains A/T")]=np.array([("A" in m) or ("T" in m) for m in d.CanonicalMotif.fillna("")])
for k in range(2,7): feat[("Motif size",str(k)+" bp" if k<6 else "6+ bp")]=(d.CanonicalMotif.fillna("").str.len().values==k) if k<6 else (d.CanonicalMotif.fillna("").str.len().values>=6)
mot=d.CanonicalMotif.fillna("NA"); n=len(d)
for mo,c in mot.value_counts().items():
    if c/n>=0.01 and mo!="NA": feat[("Motif",mo)]=(mot==mo).values
rows=[]
for (grp,lab),mk in feat.items():
    mk=np.asarray(mk,bool); a=int(mk[y].sum()); b=int(y.sum())-a; c=int(mk[~y].sum()); e=int((~y).sum())-c
    if min(a,b,c,e)==0: aa,bb,cc,ee=[x+0.5 for x in (a,b,c,e)]
    else: aa,bb,cc,ee=a,b,c,e
    orr,p=fisher_exact([[a,b],[c,e]]); se=np.sqrt(1/aa+1/bb+1/cc+1/ee); o=(aa*ee)/(bb*cc)
    rows.append(dict(group=grp,feature=lab,n_fg=a,n_bg=c,pct_fg=100*a/max(1,y.sum()),pct_bg=100*c/max(1,(~y).sum()),OR=o,lo=o*np.exp(-1.96*se),hi=o*np.exp(1.96*se),p=p))
r=pd.DataFrame(rows); r["q"]=multipletests(r.p,method="fdr_bh")[1]
r.to_csv(OUT+"enrichment_INTERNAL.csv",index=False)
x=r.copy()
for c in ["n_fg","n_bg"]: x[c]=np.where(x[c]<=20,"<=20",x[c].astype(str))
x.to_csv(OUT+"enrichment_masked.csv",index=False)
print(r[["group","feature","n_fg","pct_fg","pct_bg","OR","q"]].round(3).to_string())
