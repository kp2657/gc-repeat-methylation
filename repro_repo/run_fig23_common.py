"""Driver shared by run_fig2.py and run_fig3.py. Runs the Fig 2/3 stages in order from the Fig 1 outputs; every stage is resumable (skips finished outputs).
Prerequisite: run_fig1.py (screen table in ~/fig1_run/), the packed per-CpG sets, universe_ml2_inputs, ancestry_preds.tsv copy (see run_prep.py)."""
import os, sys, subprocess
H = os.path.expanduser("~/"); HERE = os.path.dirname(os.path.abspath(__file__)) + "/"; F = HERE + "fig23/"
OUT = H + os.environ.get("F23_RUN", "fig23_run") + "/out/"
def run(script, **env):
    e = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", F23_OUT=OUT, F23_PERS=OUT + "persons_analysis.csv", F23_ANC=H + "fig23_run/ancestry_preds.tsv", **env)
    print("RUN", script, env, flush=True); r = subprocess.run([sys.executable, F + script], env=e, cwd=HERE)
    if r.returncode: sys.exit("stage failed: " + script)
def main(expo, gain, outlier_only, eta, start="prep"):
    order = ["prep", "pcs", "scan", "anc", "combine", "finemap", "funnel"]; go = False
    for s in order:
        go = go or s == start
        if not go: continue
        if s == "prep": subprocess.run([sys.executable, F + "run_prep.py"], check=True, cwd=HERE)
        if s == "pcs": run("11b_pcs.py")
        if s == "scan": run("12b_methylation_scan.py", F23_EXPO=expo, F23_OUTLIER_ONLY="1" if outlier_only else "0", F23_WORKERS="15")
        if s == "anc": run("12c_ancestry_slopes.py", F23_EXPO=expo, F23_WORKERS="15")
        if s == "combine": run("12d_combine_fig2.py", F23_EXPO=expo)
        if s == "finemap": run("13_finemap.py", F23_EXPO=expo, F23_GAIN_ONLY="1" if gain else "0", F23_ETA=str(eta), F23_WORKERS="15")
        if s == "funnel": run("14_funnel.py", F23_EXPO=expo, F23_GAIN_ONLY="1" if gain else "0", F23_ETA=str(eta))
        if s == "funnel": run("15_figure.py", F23_EXPO=expo, F23_ETA=str(eta))
        if s == "funnel" and expo == "sum":
            run("16_features.py", F23_FINAL=OUT + "fig_sum_final/final_loci.csv", F23_TABLE=OUT + "fig2_sum/locus_table.csv", F23_FEAT=OUT + "feat_sum/")
            run("18_compose_fig2.py", F23_ETA=str(eta))  # composed Fig 2 (fig_sum_final/fig2_composed.png)
    print("FIG DONE", expo, flush=True)
