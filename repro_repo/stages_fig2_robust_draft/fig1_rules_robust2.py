"""fig1_rules.py: the single-screen Fig 1 rules (decided 2026-12-13). Input = allele lengths in bp for one locus, all persons pooled.
variable: (SD >= 1 repeat unit OR >= 0.2% Tukey-outlier alleles [1.5 IQR fences, IQR floored at 1 unit]) AND >= 4 distinct lengths (rounded to units) each supported by >= 3 alleles.
outlier (independent of variable, no distinct-length filter, no minimum far alleles): longest >= 5 x p90, OR largest gap above the median >= 5 x bulk spread (bulk = max(IQR, motif length))."""
import numpy as np
THRESH=5.0;SDU=1.0;TUKEY_FRAC=0.002;MINLEN=4;MINSUP=3;MINALLELES=1000
def clean(a):
    a=np.asarray(a,float);return a[np.isfinite(a)&(a>0)]
def variable(a,mlen):
    a=clean(a)
    if len(a)<MINALLELES:return False,np.nan,np.nan,0
    u=a/mlen;sd=float(np.std(u));q1,q3=np.percentile(u,[25,75]);iqr=max(q3-q1,1.0)
    frac=float(((u<q1-1.5*iqr)|(u>q3+1.5*iqr)).mean())
    ln,ct=np.unique(np.round(u).astype(int),return_counts=True);nsup=int((ct>=MINSUP).sum())
    return bool(((sd>=SDU)|(frac>=TUKEY_FRAC))&(nsup>=MINLEN)),sd,frac,nsup
def outlier(a,mlen):
    a=clean(a)
    if len(a)<MINALLELES:return False,np.nan,np.nan
    p90=np.percentile(a,90);med=np.median(a);q1,q3=np.percentile(a,[25,75]);sc=max(q3-q1,mlen)
    u=np.unique(a[a>med])
    gmax=0.0 if len(u)<2 else float(np.diff(np.concatenate([[med],u])).max())
    r=a.max()/p90;g=gmax/sc
    return bool((r>=THRESH)|(g>=THRESH)),float(r),float(g)

def outlier2(a,mlen):
    """Two-sided outlier (2026-12-13): upper = ratio longest >= 5 x p90 OR gap above median >= 5 x bulk; lower = shortest <= p10 / 5 OR gap below median >= 5 x bulk. bulk = max(IQR, motif length), bp."""
    a=clean(a)
    if len(a)<MINALLELES:return (False,)*4+(np.nan,)*4
    p90,p10=np.percentile(a,[90,10]);med=np.median(a);q1,q3=np.percentile(a,[25,75]);sc=max(q3-q1,mlen)
    def gap(side):
        u=np.unique(a[a>med] if side>0 else a[a<med])
        if len(u)<2 and side>0:return 0.0
        if side>0:return float(np.diff(np.concatenate([[med],u])).max())
        if len(u)<1:return 0.0
        return float(np.diff(np.concatenate([u,[med]])).max())
    ru=a.max()/p90;rl=p10/a.min();gu=gap(1)/sc;gl=gap(-1)/sc
    return bool((ru>=THRESH)|(gu>=THRESH)),bool((rl>=THRESH)|(gl>=THRESH)),bool(ru>=THRESH),bool(rl>=THRESH),float(ru),float(rl),float(gu),float(gl)


# --- robust-spread variant of the variable rule (2026-12-16): SD replaced by max(IQR/1.349, 1.4826*MAD), in repeat units.
# Tail branch (Tukey fraction) and >=MINLEN supported lengths unchanged.
def variable(a,mlen):
    a=clean(a)
    if len(a)<MINALLELES:return False,np.nan,np.nan,0
    u=a/mlen;q1,q3=np.percentile(u,[25,75]);iqr=max(q3-q1,1.0)
    spread=float(max((q3-q1)/1.349,1.4826*np.median(np.abs(u-np.median(u)))))
    frac=float(((u<q1-1.5*iqr)|(u>q3+1.5*iqr)).mean())
    ln,ct=np.unique(np.round(u).astype(int),return_counts=True);nsup=int((ct>=MINSUP).sum())
    return bool((spread>=SDU)&(nsup>=MINLEN)),spread,frac,nsup  # no tail branch (user decision 2026-12-16)
