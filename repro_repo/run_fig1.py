#!/usr/bin/env python3
"""Fig 1 end-to-end driver. No path arguments: every input comes from config/config_inputs.py.
Usage: python3 run_fig1.py [--dry]   Writes everything under ~/fig1_run/ (never into the repo, never over locked figures)."""
import os,sys,shutil,subprocess,hashlib,glob
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE+"/config")
from config_inputs import INPUTS,W,check_inputs
RUN=os.path.expanduser("~/fig1_run/"); ST=RUN+"stages/"; OUT=RUN+"out/"; NEW=RUN+"fig1_new/"
A0=INPUTS["universe_arrays_dir"]["path"]; GBED=INPUTS["universe_locus_bed"]["path"]
import os as _os
_LOC=_os.environ.get("FIG1_LOCAL_COPY")  # optional byte-identical local-disk copy of the universe inputs (faster than the bucket mount); outputs unchanged
if _LOC:
    A0=_LOC; GBED=_os.path.join(_LOC,"gc_rich_mappable_loci.bed"); print("using local copy of universe inputs:",A0,flush=True)
LT=_os.path.join(A0,"locus_table_ml2.tsv")  # locus table (motif etc.) of the current universe
for k,v in INPUTS.items():
    if not (os.path.exists(v["path"]) or __import__("glob").glob(v["path"])): sys.exit("MISSING input "+k+": "+v["path"])
check_inputs()
DRY="--dry" in sys.argv
os.makedirs(RUN,exist_ok=True)
if os.path.exists(ST): shutil.rmtree(ST)  # stages are always re-copied from the repo
shutil.copytree(HERE+"/stages",ST,ignore=shutil.ignore_patterns("outputs","__pycache__","inputs*"))
if os.path.exists(RUN+"config"): shutil.rmtree(RUN+"config")
shutil.copytree(HERE+"/config",RUN+"config",ignore=shutil.ignore_patterns("__pycache__"))  # stages import config_inputs via ../config
open(ST+"config.py","w").write('import os\nIN="'+W+'pipeline/inputs/"\nOUT="'+OUT+'"\nTHRESH=5\nMINFAR=1\nMINLEN=4\n')
for d in ["tables","figs","fig1","draft_robust/fig1"]: os.makedirs(OUT+d,exist_ok=True)
BED=RUN+"screen_bed_motifs.bed"; SCR=RUN+"screen_all_robust2.csv"; SUP=RUN+"screen_supported_robust2.csv"
env=dict(os.environ,FIG1_NEW=NEW,FIG1_BED=BED,FIG1_SCREEN=SUP,FIG1_A0=A0,FIG1_LOCUS_TABLE=LT,PYTHONPATH=ST,FIG1_SPREAD=OUT+"fig1/robust_spread_per_locus.csv",FIG1_RECEIPTS=W+"pilot/funnel_2026-12-18_ml2/funnel_receipts.tsv",FIG1_FLAGS=W+"pilot/funnel_2026-12-18_ml2/locus_flags.tsv")
py=sys.executable
steps=[("00a",[py,"00a_make_screen_bed.py",GBED,BED]),
 ("00r",[py,"00r_fig1_screen_robust2.py",A0,BED,SCR,"12"]),
 ("00yr2",[py,"00yr2_outlier_min_support_robust_notail.py",A0,BED,SCR,SUP]),
 ("00z",[py,"00z_fig1_legacy_bridge.py",SUP,BED,NEW]),
 ("02d",[py,"02d_robust_spread_per_locus.py",A0,SUP,OUT+"fig1/robust_spread_per_locus.csv"]),
 ("02b2",[py,"02b2_locus_annotation_dist.py",LT,OUT+"fig1/"]),
 ("02c",[py,"02c_catalog_features.py",LT,OUT+"fig1/"]),
 ("02",[py,"02_promoter_island.py"]),
 ("03k",[py,"03k_fig1_robust_variable.py"]),
 ("03p",[py,"03p_fig1_sketch.py"])]
START=sys.argv[sys.argv.index("--from")+1] if "--from" in sys.argv else None
seen=START is None
for n,c in steps:
    if n==START: seen=True
    if not seen: continue
    print("STAGE",n,flush=True)
    if DRY: print("  ",c); continue
    if n=="03k": # 03k reads stage-02b output from draft_robust/
        os.makedirs(OUT+"draft_robust/fig1",exist_ok=True); pass  # 03k reads OUT/fig1/locus_annotation_dist.csv written by 02b2
    with open(RUN+n+".log","w") as lf: r=subprocess.run(c,cwd=ST,env=env,stdout=lf,stderr=subprocess.STDOUT)
    if r.returncode: sys.exit("FAILED "+n+" see "+RUN+n+".log")
if not DRY:
    sys.path.insert(0,HERE+"/stages"); import fontguard
    fontguard.check_pdf_fonts(*glob.glob(OUT+"figs/*/*.pdf"))
    with open(RUN+"MANIFEST.md5","w") as m:
        for p in sorted(glob.glob(OUT+"figs/*/*.png")+glob.glob(OUT+"fig1/*.csv")+[SCR,SUP]+glob.glob(NEW+"*.csv")):
            m.write(hashlib.md5(open(p,"rb").read()).hexdigest()+"  "+p+"\n")
    print("DONE; manifest",RUN+"MANIFEST.md5")
