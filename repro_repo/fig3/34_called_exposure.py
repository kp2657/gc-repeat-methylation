"""Stage 34a: person x locus exposure matrices from the called alleles (frozen band rule, stage 32).
exposure[i,locus] = length (bp) of person i's longest COUNTING allele (gain or loss as chosen), 0 for all other persons;
NaN rows for loci not called in that direction. Rows follow locus_packed_map.csv, columns persons_analysis.csv.
Output: F23_OUT/len_calledgain.npy, len_calledloss.npy (inputs of fig23/12b with F23_EXPO=calledgain|calledloss).
Env: F3_OUT (stage 32 outputs), F23_OUT (fig23 output dir)."""
import os, numpy as np, pandas as pd
O=os.environ["F3_OUT"]; F=os.environ["F23_OUT"]
mp=pd.read_csv(F+"/locus_packed_map.csv"); pers=pd.read_csv(F+"/persons_analysis.csv")
row={int(b):i for i,b in enumerate(mp.bed_idx)}; col={int(p):j for j,p in enumerate(pers.person)}
calls=pd.read_csv(O+"/calls.csv"); cand=pd.read_csv(O+"/cand_alleles_INTERNAL.csv")
for d in ("gain","loss"):
    M=np.full((len(mp),len(pers)),np.nan,dtype="float32")
    loci=calls.loc[calls["call_"+d],"bed_idx"].astype(int).tolist()
    for b in loci: M[row[b],:]=0
    c=cand[cand[d]&cand.bed_idx.isin(loci)]
    g=c.groupby(["bed_idx","person"]).len_bp.max().reset_index()
    for b,p,l in zip(g.bed_idx,g.person,g.len_bp):
        if int(p) in col: M[row[int(b)],col[int(p)]]=l
    np.save(F+"/len_called%s.npy"%d,M); print(d,len(loci),"loci;",len(g),"person-locus carriers")
