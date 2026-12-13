#!/bin/bash
# 00_setup_vm.sh : make a fresh VM able to run the per-allele scripts. Safe to rerun (no overwrite, no delete).
# Arrays and trgt_parsed live in the bucket under inputs/old_disk/ ; scripts read them from local ~/cohort_v2, ~/trgt_parsed, ~/hap_rows2_local.
set -e
P=$HOME/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline
S=$P/inputs/old_disk
mkdir -p ~/cohort_v2/arrays ~/cohort_v2/arrays_hp_len ~/trgt_parsed ~/hap_rows2_local
cp --update=none $S/cohort_v2/arrays/*.npy $S/cohort_v2/arrays/persons.txt ~/cohort_v2/arrays/      # ~7 GB, ~3 min
cp --update=none $S/cohort_v2/arrays_hp_len/*.npy ~/cohort_v2/arrays_hp_len/
cp --update=none $S/trgt_parsed/* ~/trgt_parsed/                                                      # ~5 GB
# hap_rows2 (~125 GB, 236 files): link to bucket for light use (pilots); for full runs use the real copy:
#   cp -r --update=none $P/outputs/cpg_all/hap_rows2/. ~/hap_rows2_local/     (about 1 hour; or run 141x_copy_arrays_local.py)
for f in $P/outputs/cpg_all/hap_rows2/*.npy; do [ -e ~/hap_rows2_local/$(basename $f) ] || ln -s $f ~/hap_rows2_local/$(basename $f); done
# Keep the VM from autostopping during jobs (does not change settings): hold a kernel busy while ~/KEEPALIVE exists.
echo setup done
