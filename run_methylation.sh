#!/bin/bash
# Order of the methylation / ancestry analysis (needs ~/cohort_v2 arrays on the Workbench; not checksummed, not in run_all.sh).
set -e
cd "$(dirname "$0")"
for s in 04_outlier_allele_counts.py 05_methylation_eligibility.py 06_jadhav_funnel.py 07_graded_allele_test.py 08_graded_calibrate.py 09_artifact_checks.py 10_volcano_examples.py 11_reporting.py 12_person_covariates.py; do echo "== $s"; python $s; done
MINL=2 LOCI=all OUTNAME=allele_anc_all_l2.csv python 13_allele_by_ancestry.py
python 17a_meta_l2.py; python 17b_final_l2.py; python 18_locus_features_by_idx.py
FLOOR=0.01 python 14g_flow_volcano_example_features.py

# outlier-allele methylation (5x rule): first pass, then dose + permutation + single-test calls
python -u 19_outlier_methylation_test.py
python -u 20_outlier_examples.py
FLOOR=0.01 HETFRAC=0.25 python -u 21_outlier_dose_perm_tiers.py > logs/a21.log
