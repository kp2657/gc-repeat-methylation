#!/bin/sh
# run_all.sh: genotype table in, Figures 1-3 out. Usage: sh run_all.sh VCF_DIR PERSON_LIST BED WORKDIR
# Stage order: A0 parse -> 00 single screen (Fig 1 rules) -> 00z bridge -> 02b TSS/UTR distances -> 03f Fig 1 figure -> Fig 2 -> Fig 3.
# Fig 2 and Fig 3 still read checkpoint tables for the locus-level methylation (see README, "Methylation").
set -e
VCF_DIR=$1;PERSONS=$2;BED=$3;WORK=$4
cd "$(dirname "$0")/stages"
mkdir -p "$WORK"
python -u A0_parse_trgt.py "$PERSONS" "$VCF_DIR" "$WORK/a0" 24
python -u 00_fig1_screen.py "$WORK/a0" "$BED" "$WORK/screen_all_loci.csv" 24
python -u 00z_fig1_legacy_bridge.py "$WORK/screen_all_loci.csv" "$BED" "$WORK/fig1_new"
python -u 02b_tss_utr_distance.py
FIG1_NEW="$WORK/fig1_new" FIG1_BED="$BED" FIG1_A0="$WORK/a0" FIG1_SCREEN="$WORK/screen_all_loci.csv" python -u 03f_fig1_new_universe.py
sh run_fig2.sh
sh run_fig3.sh

# Fig 2/3 locked rebuild order: lv_423a, lv_423c, lv_423d, lv_423f, lv_423e; lv_424b, lv_424c, lv_424d, lv_425a, lv_422, lv_413, lv_426
