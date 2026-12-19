# 02c: per-locus catalog features for the genotyped universe, taken from the registered TRExplorer catalog (config INPUTS["trexplorer_catalog"]).
# Columns: LocusId, ReferenceRegionSize, ReferenceRepeatPurity, GencodeGeneRegion (+GencodeGeneName). Used by Fig 1 features (03k).
# Output: locus_catalog_features.csv in argv2. Usage: 02c_catalog_features.py <locus_table.tsv> <out_dir>
import sys,os,pandas as pd
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","config")); from config_inputs import INPUTS
COLS=["LocusId","ReferenceRegionSize","ReferenceRepeatPurity","GencodeGeneRegion","GencodeGeneName"]
def main(loc_path,out_dir):
    ids=set(pd.read_csv(loc_path,sep=chr(9),usecols=["LocusId"]).LocusId)
    out=[]
    for ch in pd.read_csv(INPUTS["trexplorer_catalog"]["path"],sep=chr(9),usecols=COLS,chunksize=250000):
        out.append(ch[ch.LocusId.isin(ids)])
    d=pd.concat(out).drop_duplicates("LocusId")
    os.makedirs(out_dir,exist_ok=True); d.to_csv(os.path.join(out_dir,"locus_catalog_features.csv"),index=False)
    print(len(ids),"locus ids;",len(d),"found in catalog; gene region missing:",int(d.GencodeGeneRegion.isna().sum()),flush=True)
if __name__=="__main__": main(sys.argv[1],sys.argv[2])
