# 18: per-locus promoter/CpG-island/motif features keyed by idx (same definitions as Figure 1; features_lib).
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__))+"/"; sys.path.insert(0,HERE); from config import IN,OUT
# Figure 1 (combined): A funnel, B variability filter, C outlier-rule schematic, D real example loci, E class within 1 kb, F paired features, G forest.
import os,sys,json,numpy as np,pandas as pd
pass; from figlib import *
from matplotlib.colors import LogNorm
from matplotlib.gridspec import GridSpec,GridSpecFromSubplotSpec
from matplotlib.patches import FancyBboxPatch
BAND="#CC79A7"
C=OUT; FIG=OUT+"figs/"
exec(open(HERE+"features_lib.py").read())
P=IN+"trgt_parsed/"
res={}
m=pd.read_pickle(IN+"merged_catalog2.pkl"); dd=pd.read_csv(IN+"str_dist_raw_all.csv"); u=pd.read_csv(C+"fig1/outlier_calls_v4.csv"); yF=u["outlier"].values.astype(bool); F,islF,tssF,utrF=features(m,dd)
fin0=pd.read_csv(IN+'final_outlier_calls.csv'); assert len(fin0)==len(m)==len(islF)
tab=pd.DataFrame(dict(idx=fin0.idx.values,isl=np.asarray(islF,bool),tss=np.asarray(tssF,bool),utr=np.asarray(utrF,bool),motif=m.CanonicalMotif.values))
tab["msize"]=tab.motif.str.len(); tab["cpg_motif"]=[("CG" in (s_+s_)) for s_ in tab.motif.values]
Q=pd.read_csv(C+"fig1/locus_promoter_island.csv"); Q["chrom"]=Q.chrom.astype(str)
k=m[["chrom","start_0based","end_1based"]].copy(); k["chrom"]=k.chrom.astype(str); k=k.merge(Q,how="left",on=["chrom","start_0based","end_1based"]); assert len(k)==len(m)
tab["island_x"]=k.island_intersect.fillna(False).values.astype(bool); tab["promoter_x"]=k.promoter_intersect.fillna(False).values.astype(bool)
tab.to_csv(C+"fig1/locus_features_by_idx.csv",index=False); print(len(tab),tab.idx.nunique(),tab[["isl","tss","utr","cpg_motif","island_x","promoter_x"]].mean().round(3).to_dict()); print(tab.motif.value_counts().head(6).to_dict())
