"""Stage 36: supplementary table for the literature (Jadhav-class) control loci: is each in the Fig 3 outlier universe, called (gain/loss), tested, Confirmed.
Env: F3_OUT, F23_OUT. Reads fig3/jadhav_controls.csv (name, chrom, start, end hg38 0-based, motif_len, class). Writes F3_OUT/figs/jadhav_controls_status.csv (person-level data not included)."""
import os, glob, pandas as pd, numpy as np
O=os.environ["F3_OUT"]; F=os.environ["F23_OUT"]; HERE=os.path.dirname(os.path.abspath(__file__))
J=pd.read_csv(HERE+"/jadhav_controls.csv"); mp=pd.read_csv(F+"/locus_packed_map.csv"); calls=pd.read_csv(O+"/calls.csv").set_index("bed_idx")
sc={d:pd.concat([pd.read_csv(f) for f in glob.glob(F+"/scan_called%s/*.csv"%d) if os.path.getsize(f)>2]).set_index("bed_idx") for d in ("gain","loss")}
fin={d:pd.read_csv(F+"/fig_called%s_final/final_loci.csv"%d).set_index("bed_idx") for d in ("gain","loss")}
rows=[]
for r in J.itertuples():
    m=mp[(mp.chrom==r.chrom)&((mp.start-r.start).abs()<=10)]
    if not len(m): rows.append(dict(name=r.name,cls=r._6,bed_idx=np.nan,note="no locus in universe")); continue
    b=int(m.iloc[(m.start-r.start).abs().argmin()].bed_idx); x=dict(name=r.name,cls=r._6,bed_idx=b,outlier=bool(m[m.bed_idx==b].outlier.iloc[0]))
    if b in calls.index:
        c=calls.loc[b]; x.update(call_gain=bool(c.call_gain),call_loss=bool(c.call_loss),n_gain_alleles=int(c.n_gain),n_loss_alleles=int(c.n_loss))
        for d in ("gain","loss"):
            if x["call_"+d] and b in sc[d].index: x[d+"_p"]=sc[d].loc[b,"p"]; x[d+"_eta2"]=sc[d].loc[b,"eta2"]
            if b in fin[d].index: x[d+"_confirmed"]=bool(fin[d].loc[b,"confirmed"])
    else: x["note"]="no window / not assessable"
    rows.append(x)
T=pd.DataFrame(rows)
for c in ("n_gain_alleles","n_loss_alleles"):
    if c in T: T[c]=[("<=20" if (pd.notna(v) and v<=20) else (v if pd.notna(v) else "")) for v in T[c]]
os.makedirs(O+"/figs",exist_ok=True); T.to_csv(O+"/figs/jadhav_controls_status.csv",index=False); print(T.drop(columns=[c for c in ("n_gain_alleles","n_loss_alleles")]).to_string(max_colwidth=22))
