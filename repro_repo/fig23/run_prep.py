#!/usr/bin/env python3
"""Shared prep driver for Figs 2 and 3 (stages 10, 11, 12a). Inputs: Fig 1 outputs (screen table from run_fig1.py), registered universe/packed/covariate paths below.
Usage: python3 fig23/run_prep.py [--from 10|11|12a]. Writes under ~/fig23_run/out/. Needs run_fig1.py to have been run (screen_supported_robust2.csv in ~/fig1_run/)."""
import os, sys, subprocess
H = os.path.expanduser("~/"); W = H + "workspace/workspace-outputs/20261117_AFF3_lrwgs_census/"; HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
OUT = H + "fig23_run/out/"; os.makedirs(OUT, exist_ok=True)
env = dict(os.environ, F23_SCREEN=H + "fig1_run/screen_supported_robust2.csv", F23_BED_OLD=W + "pipeline/inputs/trgt_v2/adv12034.trgt.bed",
  F23_BED_NEW1=W + "pilot/new_methyl/new1651.trgt.bed", F23_BED_NEW2=W + "pilot/new_methyl2/unscanned.trgt.bed",
  F23_PACK_OLD=H + "cpg_packed/", F23_PACK_NEW1=H + "cpg_packed_new/", F23_PACK_NEW2=H + "cpg_packed_new2/",
  F23_UNIV=W + "pilot/universe_ml2_inputs/", F23_COV=W + "pipeline/outputs/fig1/person_covariates.csv",
  F23_MAP=OUT + "locus_packed_map.csv", F23_PERS=OUT + "persons_analysis.csv", F23_OUT=OUT, F23_NCHECK="200", F23_WORKERS="12")
steps = [("10", "10_locus_packed_map.py"), ("11", "11_persons_lengths.py"), ("12a", "12a_methylation_matrices.py")]
start = sys.argv[sys.argv.index("--from") + 1] if "--from" in sys.argv else "10"; on = False
for k, f in steps:
    on = on or k == start
    if not on: continue
    print("STAGE", k, flush=True); r = subprocess.run([sys.executable, HERE + f], env=env)
    if r.returncode: sys.exit("stage %s failed" % k)
print("PREP DONE", flush=True)
