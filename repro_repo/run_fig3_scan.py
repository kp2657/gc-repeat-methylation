#!/usr/bin/env python3
"""run_fig3_scan.py: Fig 3 read-level chain, from the packed tables to the pooled per-person allele-length matrix (len_f3mx.npy), then the length-threshold scan.

Order (each step skipped when its outputs exist; --force reruns):
  28 windows -> 29 select -> 31b Fig 1 cut -> 29b widen selection -> 30 haplotagged-BAM read lengths (F3_LENWIN=300)
  -> 31 allele table (TRGT-matched) -> 31c TRGT-vs-read flag -> 32 allele caller -> 44c len_f3mx.npy
  -> 12e threshold/window scan (per chunk: source x chr1-22) -> 44d freeze argmax cutoff -> 47 chain inputs.
After this, run_fig23_varonly_p50.sh (12d, 13 SuSiE, final sets) and fig3/46_compose_fig3_scan.py build the figure.

Verified against the locked outputs (Dec 25-26 2026, scratch runs, one chunk or one stage at a time):
  30 (2 persons) rows identical; 32 with F3_MINCOV=10 F3_MINREADS=1 + F3_CUT + F3_EXCLUDE on full_w300 alleles, pooled with 44c: len_f3mx.npy identical
  on all 3,711 populated loci; 12e on new2_chr22 identical with F3_PCT=50 F3_NCUT=25 (default F3_NCUT=15 does NOT reproduce); 44d, 47 identical.
NOT yet verified end to end: 28, 29, 29b, 31, 31b, 31c, and the full chain in one go. 12c for exposure f3tw is not run here (see README_FIG3.md).
Environment (all optional; defaults are the Workbench layout):
  F3_HOME (~), F3_WORK (workspace outputs dir), F3_HAP (~/fig3_hap), F23_OUT (<home>/fig23_run/out/), F3_CHAIN (f3tw chain dir), F3_WORKERS (16)
Usage: python run_fig3_scan.py [--from STAGE] [--only STAGE[,STAGE]] [--dry-run] [--force] [--chunk new2_chr22]
Never run on a shared output directory you want to keep: steps write into F3_HAP, F23_OUT and F3_CHAIN.
"""
import os, sys, subprocess, argparse, shlex
HERE = os.path.dirname(os.path.abspath(__file__)); F3 = HERE + "/fig3/"; F23 = HERE + "/fig23/"
H = os.path.expanduser(os.environ.get("F3_HOME", "~")).rstrip("/") + "/"
W = os.environ.get("F3_WORK", H + "workspace/workspace-outputs/20261117_AFF3_lrwgs_census/").rstrip("/") + "/"
HP = os.environ.get("F3_HAP", H + "fig3_hap").rstrip("/") + "/"
FULL = HP + "full_w300/"; SEL29 = HP + "sel29/"
OUT = os.environ.get("F23_OUT", H + "fig23_run/out/").rstrip("/") + "/"
CH = os.environ.get("F3_CHAIN", H + "f3tw_chain").rstrip("/") + "/"
UNIV = W + "pilot/universe_ml2_inputs"; NW = os.environ.get("F3_WORKERS", "16")
PACK = dict(F3_PACK_OLD=H + "cpg_packed", F3_PACK_NEW1=H + "cpg_packed_new", F3_PACK_NEW2=H + "cpg_packed_new2")
COMMON = dict(F3_UNIV=UNIV, F3_PERS=OUT + "persons_analysis.csv", F3_MAP=OUT + "locus_packed_map.csv", F23_OUT=OUT)
CHUNKS = [s + "_chr" + str(c) for s in ("old", "new1", "new2") for c in range(1, 23)]
def chunk_steps(script, extra, expo_env, tag):
    return [(tag + ":" + c, F23 + script, dict(expo_env, F23_ONLY=c, **extra), []) for c in CHUNKS]
# (name, script, env, outputs that mark it done)
STEPS = [
 ("28", F3 + "28_windows.py", dict(F3_HAP=HP), [HP + "windows_long.csv", HP + "loci_outlier.csv"]),
 ("29", F3 + "29_select_person_loci.py", dict(F3_OUT=SEL29, F3_LOCI=HP + "loci_outlier.csv", F3_PCT="95", F3_NREF="300"), [SEL29 + "select.csv"]),
 ("31b", F3 + "31b_f1_cut.py", dict(F3_OUT=FULL), [FULL + "f1cut_per_locus.csv"]),
 ("29b", F3 + "29b_select_far_alleles.py", dict(F3_OUT=FULL, F3_CUTCSV=FULL + "f1cut_per_locus.csv", F3_SEL_IN=SEL29 + "select.csv"), [FULL + "select.csv"]),
 ("30", F3 + "30_hap_reads.py", dict(F3_OUT=FULL, F3_LOCI=HP + "loci_outlier.csv", F3_SEL=FULL + "select.csv", F3_LENWIN="300", F3_WORKERS=NW), [FULL + "reads"]),
 ("31", F3 + "31_allele_table.py", dict(F3_OUT=FULL, F3_WIN=HP + "windows_long.csv", F3_TRGT="1", F3_LENCOL="tract_bp_w", F3_WORKERS="14", **PACK), [FULL + "alleles"]),
 ("31c", F3 + "31c_trgt_read_flag.py", dict(F3_OUT=FULL, F3_WORKERS="8"), [FULL + "trgt_read_flag.csv"]),
 ("32", F3 + "32_call_alleles.py", dict(F3_OUT=FULL, F3_WIN=HP + "windows_long.csv", F3_MINCOV="10", F3_MINREADS="1", F3_CUT=FULL + "f1cut_per_locus.csv", F3_EXCLUDE=FULL + "trgt_read_flag.csv"), [FULL + "cand_alleles_INTERNAL.csv", FULL + "common_cloud_INTERNAL.csv"]),
 ("44c", F3 + "44c_person_max_length.py", dict(F3_OUT=FULL), [OUT + "len_f3mx.npy"]),
]
STEPS += chunk_steps("12e_threshold_window_scan.py", dict(F3_PCT="50", F3_NCUT="25", F3_MINA="20", F3_MAXFRAC="1.0", F23_SRC=F23), dict(F23_EXPO="f3tw", F23_OUTLIER_ONLY="1"), "12e")
STEPS += [("44d", F3 + "44d_freeze_cutoff_arm.py", dict(), [OUT + "len_f3tw.npy"]),
          ("47", F3 + "47_f3tw_chain_inputs.py", dict(F3_OUT=CH), [CH + "windows_f3tw.csv"])]
def main():
    a = argparse.ArgumentParser(); a.add_argument("--from", dest="frm"); a.add_argument("--only"); a.add_argument("--dry-run", action="store_true"); a.add_argument("--force", action="store_true"); a.add_argument("--chunk")
    g = a.parse_args(); names = [s[0] for s in STEPS]
    sel = STEPS
    if g.only: want = g.only.split(","); sel = [s for s in STEPS if s[0] in want or s[0].split(":")[0] in want]
    elif g.frm: i = [k for k, n in enumerate(names) if n == g.frm or n.split(":")[0] == g.frm][0]; sel = STEPS[i:]
    if g.chunk: sel = [s for s in sel if ":" not in s[0] or s[0].endswith(":" + g.chunk)]
    for name, script, env, outs in sel:
        done = bool(outs) and all(os.path.exists(o) for o in outs)
        e = dict(COMMON, **env)
        line = name + ": python " + os.path.basename(script) + "  [" + ("done, skip" if done and not g.force else "run") + "]"
        if g.dry_run: print(line); print("   env:", " ".join(k + "=" + shlex.quote(str(v)) for k, v in sorted(e.items()))); continue
        print(line, flush=True)
        if done and not g.force: continue
        r = subprocess.run([sys.executable, script], env=dict(os.environ, **e), cwd=os.path.dirname(script), stdin=subprocess.DEVNULL)
        if r.returncode: sys.exit("step " + name + " failed rc=" + str(r.returncode))
if __name__ == "__main__": main()
