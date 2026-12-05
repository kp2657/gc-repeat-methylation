#!/usr/bin/env python3
"""110c: call rule for the window-free outlier cross-fit (reads outlier_crossfit_INTERNAL.csv). Call = region called in both halves (>=5 CpGs, set in 110b), same sign as discovery both directions, p_adj<0.05 both, |beta_adj|>=FLOOR both, balance |cov_car-cov_ctl|/mean <= 0.10 both."""
import os, sys, numpy as np, pandas as pd
D = os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/'); X = D + 'outputs/cpg_all/'
FLOOR = float(os.environ.get('FLOOR', 0.05))
d = pd.read_csv(X + 'outlier_crossfit_INTERNAL.csv'); print('rows', len(d), d.grp.value_counts().to_dict())
for k in ('AB', 'BA'):
    for c in ('_region', '_same_sign'): d[k + c] = d[k + c].fillna(False).astype(bool) if k + c in d else False
    d[k + '_bal'] = (d[k + '_cov_car'] - d[k + '_cov_ctl']).abs() / ((d[k + '_cov_car'] + d[k + '_cov_ctl']) / 2) <= 0.10
    d[k + '_ok'] = d[k + '_region'] & d[k + '_same_sign'] & (d[k + '_p_adj'] < 0.05) & (d[k + '_beta_adj'].abs() >= FLOOR)
d['cf_nobal'] = d.AB_ok & d.BA_ok; d['cf_call'] = d.cf_nobal & d.AB_bal & d.BA_bal
d['mean_beta'] = d[['AB_beta_adj', 'BA_beta_adj']].mean(1); d['lo'] = d[['AB_lo', 'BA_lo']].min(1); d['hi'] = d[['AB_hi', 'BA_hi']].max(1)
d.to_csv(X + 'outlier_crossfit_calls_INTERNAL.csv', index=False)
print('region called AB/BA', int(d.AB_region.sum()), int(d.BA_region.sum()), 'ok AB/BA', int(d.AB_ok.sum()), int(d.BA_ok.sum()))
for g, t in d.groupby('grp'): print(g, 'loci', len(t), 'cf_nobal', int(t.cf_nobal.sum()), 'cf_call', int(t.cf_call.sum()), 'dropped by balance', int((t.cf_nobal & ~t.cf_call).sum()))
b = pd.cut(d.n_car, [0, 10, 30, 100, 300, 1e9], labels=['<=10', '10-30', '30-100', '100-300', '>300'])
print(d.groupby(b, observed=True).agg(loci=('idx', 'size'), calls=('cf_call', 'sum')).assign(rate=lambda x: (x.calls / x.loci).round(3)).to_string())
c = d[d.cf_call]; print('calls', len(c), 'positive', int((c.mean_beta > 0).sum()), 'negative', int((c.mean_beta < 0).sum()), 'median |beta|', round(float(c.mean_beta.abs().median()), 3), 'median carriers', int(c.n_car.median()))
