#!/usr/bin/env python3
"""71a: top row (A-D) of Fig 2 v2 for the primary set. A funnel; B cross-fit shift volcano; C fine-mapping PIPs; D class composition. Output outputs/figs/fig2v2_top.png (+pdf)."""
import os, sys, numpy as np, pandas as pd
HERE = os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/'); sys.path.insert(0, HERE); os.chdir(HERE)
from figlib import *
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
SC, GC, BG = '#0072B2', '#E69F00', '#B3B3B3'
X = HERE + 'outputs/cpg_all/'
P = pd.read_csv(HERE + 'outputs/fig1/primary_step_graded.csv')
nh = pd.read_csv(X + 'crossfit_nonhits_bal_INTERNAL.csv'); h = pd.read_csv(X + 'crossfit_hits_bal_INTERNAL.csv'); T = pd.concat([nh, h], ignore_index=True)
sg = pd.read_csv(X + 'susie_all_INTERNAL.csv'); st = pd.read_csv(X + 'susie_step_all_INTERNAL.csv')
tg = pd.read_csv(X + 'region_means/targets.csv'); tg['k'] = range(len(tg))
cl = np.where(P.cls == 'step_off', 'step', np.where(P.cls == 'graded', 'graded', 'amb')); cmap = dict(zip(P.idx.astype(int), cl))
fig = plt.figure(figsize=(7.6, 3.5)); ax = {}
# A funnel
a = fig.add_axes([0.0, 0.02, 0.27, 0.96]); a.axis('off'); a.set_xlim(0, 1); a.set_ylim(0, 1)
def box(y, txt, n, col, w=0.62, hgt=0.12, x=0.2):
    a.add_patch(FancyBboxPatch((x, y), w, hgt, boxstyle='round,pad=0.005,rounding_size=0.02', fc=col, ec='none'))
    a.text(x + w / 2, y + hgt * 0.66, '{:,}'.format(n), ha='center', va='center', fontsize=7, fontweight='bold', color='k' if col in ('#DDDDDD', BG, '#F0F0F0') else 'w'); a.text(x + w / 2, y + hgt * 0.28, txt, ha='center', va='center', fontsize=7, color='k' if col in ('#DDDDDD', BG, '#F0F0F0') else 'w')
def arrow(y1, y0, txt):
    a.annotate('', xy=(0.51, y0), xytext=(0.51, y1), arrowprops=dict(arrowstyle='-|>', lw=0.7, color='0.3')); a.text(0.54, (y1 + y0) / 2, txt, fontsize=7, va='center', color='0.2')
box(0.86, 'Variable repeats', 12020, '#7F7F7F'); arrow(0.86, 0.75, '>=10 phased persons')
box(0.63, 'Testable', 5183, '#56B4E9'); arrow(0.63, 0.52, 'both halves, >=5 CpGs,' + chr(10) + 'balanced coverage')
box(0.40, 'Cross-fit calls', 463, '#0072B2'); arrow(0.40, 0.29, 'SuSiE: repeat PIP > 0.5')
box(0.17, 'Repeat-supported', 344, '#003F66')
for xx, (lab, n, col) in zip((0.05, 0.38, 0.71), (('Step-off', 34, SC), ('Graded', 55, GC), ('Ambiguous', 255, BG))):
    a.add_patch(FancyBboxPatch((xx, 0.0), 0.26, 0.1, boxstyle='round,pad=0.005,rounding_size=0.02', fc=col, ec='none')); a.text(xx + 0.13, 0.066, str(n), ha='center', va='center', fontsize=7, fontweight='bold', color='k' if col == BG else 'w'); a.text(xx + 0.13, 0.027, lab, ha='center', va='center', fontsize=7, color='k' if col == BG else 'w')
    a.annotate('', xy=(xx + 0.13, 0.1), xytext=(0.51, 0.17), arrowprops=dict(arrowstyle='-', lw=0.6, color='0.5'))
# B volcano
b = fig.add_axes([0.36, 0.13, 0.17, 0.70]); T['p'] = np.fmax(T.AB_p, T.BA_p); v = T[np.isfinite(T.beta) & np.isfinite(T.p)]
YC = lambda p: np.minimum(-np.log10(np.maximum(p, 1e-300)), 100)
b.scatter(v.beta, YC(v.p), s=1.5, color='#D9D9D9', lw=0, rasterized=True)
for key, col in (('amb', BG), ('step', SC), ('graded', GC)):
    q = v[[cmap.get(int(i), None) == key for i in v.idx]]; b.scatter(q.beta, YC(q.p), s=5, color=col if key != 'amb' else '#7F7F7F', lw=0, label={'amb': 'Ambiguous', 'step': 'Step-off', 'graded': 'Graded'}[key])
b.set_xlabel('Long - short shift (region mean)', fontsize=7); b.set_ylabel('-log10 p, weaker half (capped at 100)', fontsize=7); b.set_ylim(-3, 104); b.tick_params(labelsize=7); b.axvline(0, color='k', lw=0.5, ls=':')
# C PIP scatter
c = fig.add_axes([0.63, 0.13, 0.17, 0.70]); S0 = sg.set_index('k'); S1 = st.set_index('k')
rows = []
for k in S0.index:
    r = S0.loc[k]; pr, tp = r.pip_rep, r.top_pip
    if k in S1.index: pr, tp = max(pr, S1.loc[k].pip_rep), S1.loc[k].top_pip
    rows.append((k, r.grp, pr, tp))
Q = pd.DataFrame(rows, columns=['k', 'grp', 'pr', 'tp']); rng = np.random.default_rng(3)
for g, col, lab in (('nonhit', '#7F7F7F', 'Non-hit calls'), ('hit', '#D55E00', 'Known hits')):
    z = Q[Q.grp == g]; c.scatter(z.tp + rng.normal(0, 0.008, len(z)), z.pr + rng.normal(0, 0.008, len(z)), s=4, color=col, lw=0, alpha=0.7, label=lab)
c.axhline(0.5, color='k', lw=0.5, ls=':'); c.set_xlabel('Top SNP PIP', fontsize=7); c.set_ylabel('Repeat PIP', fontsize=7); c.tick_params(labelsize=7)
# D composition
d = fig.add_axes([0.88, 0.13, 0.11, 0.70]); gp = P.groupby(['grp', 'cls']).size().unstack(fill_value=0)
bot = np.zeros(2)
for nm, col, lab in (('step_off', SC, 'Step-off'), ('graded', GC, 'Graded')):
    vals = np.array([gp.loc[g, nm] / gp.loc[g].sum() * 100 if nm in gp.columns else 0 for g in ('hit', 'nonhit')]); d.bar([0, 1], vals, bottom=bot, color=col, width=0.7); bot += vals
amb = 100 - bot; d.bar([0, 1], amb, bottom=bot, color=BG, width=0.7); d.set_xticks([0, 1]); d.set_xticklabels(['Hits\n(n=%d)' % gp.loc['hit'].sum(), 'Non-hit\n(n=%d)' % gp.loc['nonhit'].sum()], fontsize=7); d.set_ylabel('% of group', fontsize=7); d.tick_params(labelsize=7)
for axx in (b, c, d):
    for sp in ('top', 'right'): axx.spines[sp].set_visible(False)
b.legend(fontsize=6, frameon=False, loc='upper center', bbox_to_anchor=(0.5, 1.16), ncol=3, handletextpad=0.1, columnspacing=0.6, markerscale=1.5); c.legend(fontsize=6, frameon=False, loc='upper center', bbox_to_anchor=(0.5, 1.16), ncol=2, handletextpad=0.1, columnspacing=0.6, markerscale=1.5)
for axx, l in ((a, 'A'), (b, 'B'), (c, 'C'), (d, 'D')): fig.text((axx.get_position().x0 if l != 'A' else 0.005), 0.97, l, fontsize=10, fontweight='bold', va='top')
PAL.save(fig, HERE + 'outputs/figs/fig2v2_top', dpi=300); print('top saved', flush=True)
