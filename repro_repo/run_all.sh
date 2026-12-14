#!/bin/sh
# run_all.sh: genotype table in, Figures 1-3 out. Usage: sh run_all.sh VCF_DIR PERSON_LIST BED WORKDIR
# Stage order: A0 parse -> 00 single screen (Fig 1 rules) -> [Fig 1 figure stages: TODO adapt to screen table] -> Fig 2 -> Fig 3.
# Fig 2 and Fig 3 still read checkpoint tables for the locus-level methylation (see README, "Methylation").
set -e
VCF_DIR=$1;PERSONS=$2;BED=$3;WORK=$4
cd "$(dirname "$0")/stages"
mkdir -p "$WORK"
python -u A0_parse_trgt.py "$PERSONS" "$VCF_DIR" "$WORK/a0" 24
python -u 00_fig1_screen.py "$WORK/a0" "$BED" "$WORK/screen_all_loci.csv" 24
python -u stages/00z_fig1_legacy_bridge.py "$WORK/screen_all_loci.csv" "$BED" "$WORK/fig1_new"
echo "TODO: point 03e inputs (variable_repeat_flags.csv, outlier_calls_v4.csv) at $WORK/fig1_new and adapt the loci-universe reads"
sh run_fig2.sh
sh run_fig3.sh
