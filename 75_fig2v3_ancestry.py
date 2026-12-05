#!/usr/bin/env python3
"""75: ancestry volcano row for Fig 2 v3 (E-J): per-ancestry paired shift volcanos and inverse-variance meta volcano for the 336 primary loci. Output outputs/figs/fig2v3_anc.png (+pdf)."""
import os, sys, numpy as np, pandas as pd
HERE = os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/'); sys.path.insert(0, HERE); os.chdir(HERE)
from figlib import *
import matplotlib.pyplot as plt
d = pd.read_csv(HERE + 'outputs/cpg_all/ancestry_paired_INTERNAL.csv')
YC = lambda p: np.minimum(-np.log10(np.maximum(p, 1e-300)), 100)
panels = [('afr', 'African', 'beta_afr', 'p_afr', 'n_afr'), ('amr', 'Admixed Amer.', 'beta_amr', 'p_amr', 'n_amr'), ('eas', 'East Asian', 'beta_eas', 'p_eas', 'n_eas'), ('eur', 'European', 'beta_eur', 'p_eur', 'n_eur'), ('sas', 'South Asian', 'beta_sas', 'p_sas', 'n_sas'), ('meta', 'Meta-analysis', 'beta_meta', 'p_meta', None)]
fig, axs = plt.subplots(1, 6, figsize=(7.6, 1.9), sharex=True, sharey=True)
for ax, (key, lab, bc, pc, nc) in zip(axs, panels):
    v = d[np.isfinite(d[bc]) & np.isfinite(d[pc])]
    ax.scatter(v[bc], YC(v[pc]), s=3, color='#0072B2', lw=0, alpha=0.8); ax.axvline(0, color='k', lw=0.5, ls=':')
    ax.set_title('%s' % lab + chr(10) + '(%d loci)' % len(v), fontsize=7); ax.set_xlabel('Long - short shift', fontsize=7); ax.tick_params(labelsize=7)
    ax.set_xlim(-1, 1); ax.set_ylim(-3, 104); ax.set_xticks([-1, 0, 1])
    for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
axs[0].set_ylabel('-log10 p (capped at 100)', fontsize=7)
fig.subplots_adjust(left=0.07, right=0.99, bottom=0.27, top=0.72, wspace=0.12)
for ax, l in zip(axs, 'EFGHIJ'): ax.text(-0.05, 1.42, l, transform=ax.transAxes, fontsize=10, fontweight='bold')
PAL.save(fig, HERE + 'outputs/figs/fig2v3_anc', dpi=300); print('anc saved', flush=True)
