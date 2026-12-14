"""00z_fig1_legacy_bridge.py: converts the single-screen output (screen_all_loci.csv from 00_fig1_screen.py) into the legacy-schema tables that the Fig 1 figure stages read.
Usage: python 00z_fig1_legacy_bridge.py SCREEN_CSV BED OUT_DIR
Writes OUT_DIR/variable_repeat_flags.csv (bed_idx,chrom,s,e,sd,nout,variable_stage1,nlen_distinct,variable) and OUT_DIR/outlier_calls_v4.csv (idx,r_p90,gap_up,ratio_rule,gap_rule,outlier), one row per locus with data, idx = BED row index.
ratio_rule = longest/p90 >= 5; gap_rule = gap above median / bulk spread >= 5 (fig1_rules.THRESH); outlier = either."""
import sys,os,numpy as np,pandas as pd
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import fig1_rules as F
scr,bed,out=sys.argv[1:4];os.makedirs(out,exist_ok=True)
s=pd.read_csv(scr)
b=pd.read_csv(bed,sep=chr(9),header=None,usecols=[0,1,2],names=["chrom","s","e"])
s=s[s.n_alleles>0].copy()
s["e"]=b["e"].values[s.bed_idx.values]
v=pd.DataFrame({"bed_idx":s.bed_idx,"chrom":s.chrom,"s":s.start,"e":s.e,"sd":s.sd_units,"nout":(s.tukey_frac*s.n_alleles).fillna(0).round().astype(int),"variable_stage1":s.variable,"nlen_distinct":s.n_support.fillna(0).astype(int),"variable":s.variable})
v.to_csv(os.path.join(out,"variable_repeat_flags.csv"),index=False)
o=pd.DataFrame({"idx":s.bed_idx,"r_p90":s.ratio,"gap_up":s.gap,"ratio_rule":s.ratio>=F.THRESH,"gap_rule":s.gap>=F.THRESH})
o["outlier"]=s.outlier.values
o.to_csv(os.path.join(out,"outlier_calls_v4.csv"),index=False)
chk=(o.ratio_rule|o.gap_rule).values==o.outlier.values
print("loci",len(s),"variable",int(v.variable.sum()),"outlier",int(o.outlier.sum()),"rule-consistent",bool(chk.all()),"mismatch",int((~chk).sum()))
