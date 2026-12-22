#!/usr/bin/env python3
"""Fig 3 chain on the per-locus dynamic call rule (stages 41-42), parallel to run_fig3.py (frozen p5/p95 rule untouched).
Usage: python3 run_fig3_dyn.py [--from STAGE]; stages: call, exposure, scan, anc, combine, finemap, funnel.
Outputs use the exposure names dyngain / dynloss (scan_dyn*, fig2_dyn*, fig_dyn*_final)."""
import sys, os, subprocess
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import run_fig23_common as C
H = C.H; OUT = C.OUT; HERE = C.HERE; F3 = HERE + "fig3/"; HP = H + os.environ.get("F3_HP", "fig3_hap/full") + "/"
def r3(script, **env):
    e = dict(os.environ, OMP_NUM_THREADS="1", F23_OUT=OUT, F3_OUT=HP, **env)
    print("RUN", script, flush=True); r = subprocess.run([sys.executable, F3 + script], env=e, cwd=HERE)
    if r.returncode: sys.exit("stage failed: " + script)
start = sys.argv[sys.argv.index("--from") + 1] if "--from" in sys.argv else "call"
order = ["call", "exposure", "scan", "anc", "combine", "finemap", "funnel"]; go = False
for s in order:
    go = go or s == start
    if not go: continue
    if s == "call": r3("41_dynamic_call_rule.py")
    if s == "exposure": r3("42_dyn_exposure.py")
    for d, g in (("gain", "1"), ("loss", "0")):
        e = "dyn" + d
        if s == "scan": C.run("12b_methylation_scan.py", F23_EXPO=e, F23_OUTLIER_ONLY="1", F23_WORKERS="15")
        if s == "anc": C.run("12c_ancestry_slopes.py", F23_EXPO=e, F23_WORKERS="15")
        if s == "combine": C.run("12d_combine_fig2.py", F23_EXPO=e)
        if s == "finemap": C.run("13_finemap.py", F23_EXPO=e, F23_GAIN_ONLY=g, F23_ETA="0.0", F23_WORKERS="15")
        if s == "funnel": C.run("14_funnel.py", F23_EXPO=e, F23_GAIN_ONLY=g, F23_ETA="0.0")
print("DONE dyn chain")
