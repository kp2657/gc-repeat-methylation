# One-off provenance script (2026-11-22): assembles census/pipeline from the development copies.
# Copies every input the pipeline reads into pipeline/inputs/ with a SHA-256 manifest, copies + renames the scripts, and rewrites their paths.
import os,re,shutil,hashlib
H=os.path.expanduser("~"); R=H+"/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/"; PL=R+"pipeline/"; DEV=H+"/clust/pipeline/"
for d in ["inputs/trgt_parsed","inputs/trgt_s1_parsed","inputs/build","inputs/trgt_v2","outputs/fig1","outputs/tables","outputs/figs","fonts","tools"]: os.makedirs(PL+d,exist_ok=True)
IN_MAP={ # new relative path : original absolute path
 "cpgIslandExt.txt.gz":H+"/clust/cpgIslandExt.txt.gz","ncbiRefSeqCurated.txt.gz":H+"/clust/ncbiRefSeqCurated.txt.gz","merged_catalog2.pkl":H+"/clust/merged_catalog2.pkl",
 "str_dist_raw_all.csv":H+"/clust/str_dist_raw_all.csv","final_outlier_calls.csv":H+"/clust/final_outlier_calls.csv",
 "trgt_parsed/long_len_loci_major.npy":H+"/trgt_parsed/long_len_loci_major.npy","trgt_parsed/short_len_loci_major.npy":H+"/trgt_parsed/short_len_loci_major.npy",
 "trgt_s1_parsed/loci.tsv":H+"/trgt_s1_parsed/loci.tsv","trgt_s1_parsed/locus_stats_units_v2.npz":H+"/trgt_s1_parsed/locus_stats_units_v2.npz",
 "build/gcrich_loci.tsv.gz":R+"pilot/build/gcrich_loci.tsv.gz","trgt_v2/adv12034.trgt.bed":R+"pilot/trgt_v2/adv12034.trgt.bed"}
def sha(p):
    h=hashlib.sha256()
    with open(p,"rb") as f:
        for b in iter(lambda:f.read(1<<24),b""): h.update(b)
    return h.hexdigest()
man=[]; src=[]
for rel,o in IN_MAP.items():
    dst=PL+"inputs/"+rel
    if not os.path.exists(dst): shutil.copy2(o,dst)
    a,b=sha(o),sha(dst); assert a==b,rel; man.append("%s  %s"%(b,rel)); src.append("%s\t%s"%(rel,o.replace(H,"~")))
open(PL+"inputs/MANIFEST.sha256","w").write("\n".join(man)+"\n"); open(PL+"inputs/SOURCES.tsv","w").write("input\toriginal_location_2026-11-22\n"+"\n".join(src)+"\n")
shutil.copy2(H+"/workspace/workspace-outputs/20261011_IOP_nonIOP/poag_progression_v4/src/palette.py",PL+"palette.py")
for f in os.listdir(H+"/.fonts"):
    if f.endswith(".otf"): shutil.copy2(H+"/.fonts/"+f,PL+"fonts/"+f)
open(PL+"config.py","w").write('import os\nHERE=os.path.dirname(os.path.abspath(__file__))+"/"\nIN=HERE+"inputs/"\nOUT=HERE+"outputs/"\nfor _d in ("fig1","tables","figs"): os.makedirs(OUT+_d,exist_ok=True)\n')
HDR='import os,sys; HERE=os.path.dirname(os.path.abspath(__file__))+"/"; sys.path.insert(0,HERE); from config import IN,OUT\n'
NAMES=["merged_catalog2.pkl","str_dist_raw_all.csv","cpgIslandExt.txt.gz","ncbiRefSeqCurated.txt.gz","final_outlier_calls.csv"]
def patch(t):
    t=t.replace('H+"/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pilot/trgt_v2/','IN+"trgt_v2/')
    t=t.replace('Pl+"build/','IN+"build/').replace('Pl+"trgt_v2/','IN+"trgt_v2/').replace('H+"/trgt_s1_parsed/','IN+"trgt_s1_parsed/').replace('H+"/trgt_parsed/','IN+"trgt_parsed/')
    for n in NAMES: t=t.replace('C+"%s"'%n,'IN+"%s"'%n)
    t=t.replace('C=H+"/clust/"','C=OUT').replace('C=os.path.expanduser("~")+"/clust/"','C=OUT').replace('FIG=Pl+"figs/"','FIG=OUT+"figs/"')
    t=t.replace('exec(open(C+"pipeline/02_outlier_features.py").read())','exec(open(HERE+"features_lib.py").read())')
    t=t.replace('sys.path.insert(0,os.path.expanduser("~")+"/clust/pipeline")','pass')
    t=t.replace('sys.path.insert(0,H+"/workspace/workspace-outputs/20261011_IOP_nonIOP/poag_progression_v4/src")','sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))')
    return t
for old,new,hdr in [("00_variable_set.py","00_variable_set.py",1),("01_outlier_calls.py","01_outlier_calls.py",1),("09_promoter_island.py","02_promoter_island.py",1),("02_outlier_features.py","features_lib.py",0),("08_fig1_main.py","03_fig1_main.py",1),("figlib.py","figlib.py",0)]:
    t=patch(open(DEV+old).read()); open(PL+new,"w").write((HDR if hdr else "")+t)
fl=open(PL+"figlib.py").read(); print("figlib font lines:",[l for l in fl.split(chr(10)) if ".fonts" in l or "addfont" in l])
open(PL+"tools/setup_pipeline_2026-11-22.py","w").write(open(__file__).read() if "__file__" in globals() else "")
for s in ["00_variable_set.py","01_outlier_calls.py","02_promoter_island.py","features_lib.py","03_fig1_main.py","figlib.py"]:
    t=open(PL+s).read(); print(s,"leftover home paths:",[l.strip()[:90] for l in t.split(chr(10)) if "expanduser" in l or "/clust" in l or "20261117" in l or "20261011" in l][:4])