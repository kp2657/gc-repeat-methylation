#!/bin/sh
# Fig 2 (357), run from pipeline/. Upstream (variable set, eta2 funnel, ancestry replication rep4, region means) is unchanged: see README.md Fig 2 section.
# Conditioning scan (needs ~/two_way_ks.txt and env W=0..2, NW=3): 
#   for w in 0 1 2; do W=$w NW=3 python 300_two_way_shard.py; done
#   loci whose person filter leaves nobody (4891, 11182, 11232): KS=<k> OUTF=$HOME/two_way_x<k>_INTERNAL.csv python 300_two_way_snpfilter.py
set -e
python 300b_fig2_final_set.py
python 263_fig2v7_ABC.py            # panels A (funnel), B, C
python 269a_fig2_HK_features_v7.py; python 269e_fig2v6_HK_three_v7.py; python 269f_fig2v6_HK_rows_v7.py   # panels F-I
python 265d_fig2_final_compose_v7.py   # composes fig2_final_draft.png/.pdf; copy to fig2_LOCKED_* when final
