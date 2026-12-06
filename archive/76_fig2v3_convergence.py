#!/usr/bin/env python3
"""76: ancestry convergence row for Fig 2 v3 (K-O): each group's shift vs the inverse-variance meta of the other four groups (leave-one-out), 336 primary loci. Output outputs/figs/fig2v3_conv.png (+pdf) and outputs/cpg_all/ancestry_convergence_INTERNAL.csv (aggregate stats printed)."""
import os, sys, numpy as np, pandas as pd
from scipy import stats
HERE = os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/'); sys.path.insert(0, HERE); os.chdir(HERE)
from figlib import *
import matplotlib.pyplot as plt
d = pd.read_csv(HERE + 'outputs/cpg_all/ancestry_paired_INTERNAL.csv'); GR = ['afr', 'amr', 'eas', 'eur', 'sas']; NM = dict(afr='African', amr='Admixed Amer.', eas='East Asian', eur='European', sas='South Asian')
fig, axs = plt.subplots(1, 5, figsize=(7.6, 1.9), sharex=True, sharey=True); rows = []
for ax, g in zip(axs, GR):
    x, y = [], []
    for _, r in d.iterrows():
        if not np.isfinite(r['beta_' + g]): continue
        o = [h for h in GR if h != g and np.isfinite(r['beta_' + h]) and r['se_' + h] > 0]
        if not o: continue
        w = np.array([1 / r['se_' + h] ** 2 for h in o]); b = np.array([r['beta_' + h] for h in o]); x.append(float((w * b).sum() / w.sum())); y.append(float(r['beta_' + g]))
    x = np.array(x); y = np.array(y); rr = stats.pearsonr(x, y)[0]; sp = stats.spearmanr(x, y)[0]; sg = float((np.sign(x) == np.sign(y)).mean())
    ax.scatter(x, y, s=3, color='#0072B2', lw=0, alpha=0.8); ax.plot([-1, 1], [-1, 1], color='k', lw=0.5, ls=':')
    ax.set_title('%s' % NM[g] + chr(10) + 'r = %.2f, n = %d' % (rr, len(x)), fontsize=7); ax.set_xlim(-1, 1); ax.set_ylim(-1, 1); ax.set_xticks([-1, 0, 1]); ax.set_yticks([-1, 0, 1]); ax.tick_params(labelsize=7); ax.set_xlabel('Other four groups', fontsize=7)
    for sp_ in ('top', 'right'): ax.spines[sp_].set_visible(False)
    rows.append(dict(group=g, n=len(x), pearson=rr, spearman=sp, same_sign=sg)); print(g, len(x), 'pearson %.3f spearman %.3f same sign %.3f' % (rr, sp, sg), flush=True)
axs[0].set_ylabel('Shift in group', fontsize=7)
fig.subplots_adjust(left=0.07, right=0.99, bottom=0.27, top=0.72, wspace=0.12)
for ax, l in zip(axs, 'KLMNO'): ax.text(-0.05, 1.42, l, transform=ax.transAxes, fontsize=10, fontweight='bold')
pd.DataFrame(rows).to_csv(HERE + 'outputs/cpg_all/ancestry_convergence_INTERNAL.csv', index=False)
PAL.save(fig, HERE + 'outputs/figs/fig2v3_conv', dpi=300); print('conv saved', flush=True)
