#!/bin/bash
# run_fig2_v6.sh : commands that produced the Fig 2 v6 numbers and panels (record of 2026-12-04/05). Run from pipeline/ after 00_setup_vm.sh.
# 1. relatedness-filtered per-ancestry slopes on the 730 testable loci (8 shards on the big VM; 4 on the 4-core VM):
#    for k in 0..7: LOCI=$(cat outputs/cpg_all/fig2_rerun_loci_INTERNAL.txt) OUTPFX=ancslope4 SHARD=$k NSH=8 python -u 266_ancslope_unrelated.py
# 2. null calibration (lengths permuted among persons), same loci:
#    for k in 0..7: NULLSEED=1 LOCI=$(cat outputs/cpg_all/fig2_rerun_loci_INTERNAL.txt) OUTPFX=ancnull4 SHARD=$k NSH=8 python -u 266_ancslope_unrelated.py
#    result 12-05: null z sd 1.00-1.08 (afr 1.08), frac |z|>1.96 4-7%  => slope P values calibrated
# 3. replication table fig2_rep4_INTERNAL.csv (692 of 730) comes from ancslope4 + fig2_rep3 dsign; code: replication rule block in 264_fig2v6_DE.py (n_k>=100, >=2 ancestries, same sign, IV meta z, BH q<0.05)
python 263_fig2v6_ABC.py      # A funnel (counts 11258/11024/4494/912 hard-coded and recorded 12-04; 692 from rep4; 230 from final set), B, C
python 264_fig2v6_DE.py       # D, E volcano (x methylation difference, y -log10 P)
python 265_fig2v6_compose.py  # composed draft outputs/figs/fig2v6_draft.png (F, G, H-K placeholders)
