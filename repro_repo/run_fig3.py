#!/usr/bin/env python3
"""Reproduce Fig 3 from scripts alone (called-allele design, decisions of 2026-12-20): python3 run_fig3.py [--from STAGE].
Stages in order: prep, pcs, scanlong (window per locus), windows, select, reads, alleles, call, exposure, scan, anc, combine, finemap, funnel, compose (compose also writes the literature-control table, stage 36).
Every stage is resumable (skips finished outputs). reads is the long one (haplotagged BAM scan, about 3 h on 16 workers via gcsfuse).
Prerequisite: run_fig1.py outputs, packed CpG sets, universe_ml2_inputs, ancestry_preds.tsv copy (see run_prep.py). Person-level files stay in ~/fig3_hap (not in the repo)."""
import sys, os, subprocess
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import run_fig23_common as C
H=C.H; OUT=C.OUT; HERE=C.HERE; F3=HERE+"fig3/"; HP=H+"fig3_hap/full/"; WORK=H+"fig3_hap/"
W=H+"workspace/workspace-outputs/20261117_AFF3_lrwgs_census/"; UNIV=W+"pilot/universe_ml2_inputs"
PACK=dict(F3_PACK_OLD=H+"cpg_packed",F3_PACK_NEW1=H+"cpg_packed_new",F3_PACK_NEW2=H+"cpg_packed_new2")
def r3(script, **env):
    e=dict(os.environ,OMP_NUM_THREADS="1",F23_OUT=OUT,F3_OUT=HP,F3_HAP=WORK,F3_MAP=OUT+"locus_packed_map.csv",F3_PERS=OUT+"persons_analysis.csv",F3_WIN=WORK+"windows_long.csv",F3_UNIV=UNIV,F3_LOCI=WORK+"loci_outlier.csv",**env)
    print("RUN", script, flush=True); r=subprocess.run([sys.executable, F3+script], env=e, cwd=HERE)
    if r.returncode: sys.exit("stage failed: "+script)
def main(start="prep", eta=0.0):
    order=["prep","pcs","scanlong","windows","select","reads","alleles","call","exposure","scan","anc","combine","finemap","funnel","compose"]; go=False
    for s in order:
        go = go or s==start
        if not go: continue
        if s=="prep": subprocess.run([sys.executable, C.F+"run_prep.py"], check=True, cwd=HERE)
        if s=="pcs": C.run("11b_pcs.py")
        if s=="scanlong": C.run("12b_methylation_scan.py", F23_EXPO="long", F23_OUTLIER_ONLY="1", F23_WORKERS="15")
        if s=="windows": r3("28_windows.py")
        if s=="select": r3("29_select_person_loci.py", F3_OUT=HP, F3_PCT="95", F3_NREF="300")
        if s=="reads": r3("30_hap_reads.py", F3_SEL=HP+"select.csv", F3_WORKERS="16")
        if s=="alleles": r3("31_allele_table.py", F3_WORKERS="14", **PACK)
        if s=="call": r3("32_call_alleles.py", F3_MINCOV="20")
        if s=="exposure": r3("34_called_exposure.py")
        for d,g in (("gain","1"),("loss","0")):
            e="called"+d
            if s=="scan": C.run("12b_methylation_scan.py", F23_EXPO=e, F23_OUTLIER_ONLY="1", F23_WORKERS="15")
            if s=="anc": C.run("12c_ancestry_slopes.py", F23_EXPO=e, F23_WORKERS="15")
            if s=="combine": C.run("12d_combine_fig2.py", F23_EXPO=e)
            if s=="finemap": C.run("13_finemap.py", F23_EXPO=e, F23_GAIN_ONLY=g, F23_ETA=str(eta), F23_WORKERS="15")
            if s=="funnel": C.run("14_funnel.py", F23_EXPO=e, F23_GAIN_ONLY=g, F23_ETA=str(eta))
        if s=="compose":
            r3("35_compose_fig3.py"); r3("36_jadhav_controls.py")
            G=OUT+"fig_calledgain_final/final_loci.csv"; L=OUT+"fig_calledloss_final/final_loci.csv"
            for nm,fin in (("f3_both",G+","+L),("f3_gain",G),("f3_loss",L)):
                os.environ.setdefault("F3_BEDS", "12226:gain,85918:gain,95254:gain,96134:loss")  # AFF3, LINGO3 + automatic top gain/loss example picks of stage 39 (frozen)
                r3("40_example_tracks.py")  # per-CpG tracks for the example loci (INTERNAL)
                C.run("16_features.py", F23_FINAL=fin, F23_TABLE=OUT+"fig2_calledgain/locus_table.csv", F23_BG=WORK+"windows_long.csv", F23_FEAT=OUT+"feat_"+nm+"/")
            r3("39_compose_fig3_approved.py")
            r3("38_controls_figure.py")  # supplementary literature-control figure  # composed Fig 3 (F3_OUT/figs/fig3_full_INTERNAL.png)
    print("FIG3 DONE")
if __name__=="__main__":
    start=sys.argv[sys.argv.index("--from")+1] if "--from" in sys.argv else "prep"
    eta=float(sys.argv[sys.argv.index("--eta")+1]) if "--eta" in sys.argv else 0.0
    main(start, eta)
