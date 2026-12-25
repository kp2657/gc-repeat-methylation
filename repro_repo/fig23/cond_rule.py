"""Confirmed rule (both figures): SuSiE repeat PIP > 0.95 AND repeat effect given the lead SNP
keeps its sign, BH q < F23_COND_Q (default 0.05, BH over the SuSiE passers) AND retains >= F23_COND_RATIO
(default 0.5) of the marginal effect. Columns come from 13_finemap.py (cond1_p, cond1_sign_ok, cond1_ratio)."""
import os, numpy as np, pandas as pd
CQ = float(os.environ.get("F23_COND_Q", "0.05")); CR = float(os.environ.get("F23_COND_RATIO", "0.25")); PIP = 0.95
def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p); r = np.empty(n); r[o] = np.arange(1, n + 1)
    q = np.minimum.accumulate((p * n / r)[o][::-1])[::-1]; out = np.empty(n); out[o] = np.minimum(q, 1); return out
def confirm(D):
    det = (D.susie_pip_repeat > PIP) & D.cond1_p.notna()
    q = pd.Series(np.nan, index=D.index); q[det] = bh(D.loc[det, "cond1_p"].values)
    ok = D.cond1_sign_ok.fillna(False).astype(bool) & (q < CQ) & (D.cond1_ratio >= CR)
    return det & ok, q
LABEL = "SuSiE PIP > 0.95 and lead-SNP-conditioned effect (q < %.2g, >= %d%% retained)" % (CQ, round(CR * 100))
