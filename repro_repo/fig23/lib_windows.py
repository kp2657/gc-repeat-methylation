"""lib_windows.py: shared window search + permutation wrapper + run manifest. Used by BOTH the Fig 2 and Fig 3 chains. Constants come from config_fixed_criteria.py (window rule). Created 2026-12-17."""
import numpy as np, os, json, time, hashlib
GAP=200; MINW=3
def find_window(score, pos, minw=MINW, gap=GAP):
    """Contiguous run of >=3 CpGs (blocks break where consecutive CpGs are >gap bp apart) maximizing sum(score)/sqrt(width). Returns (stat, (i0,i1)) with inclusive CpG indices, or (0.0,None)."""
    br=np.where(np.diff(pos)>gap)[0]+1; st=np.r_[0,br]; en=np.r_[br,len(score)]; best=(0.0,None)
    for a,b in zip(st,en):
        m=b-a
        if m<minw: continue
        cs=np.r_[0,np.cumsum(score[a:b])]
        for w in range(minw,m+1):
            v=(cs[w:]-cs[:-w])/np.sqrt(w); i=int(np.argmax(v))
            if v[i]>best[0]: best=(float(v[i]),(a+i,a+i+w-1))
    return best
def perm_test(observed_fn, null_fn, nperm, rng):
    """observed_fn() -> stat (the whole search incl. window choice); null_fn(rng) -> stat on one permuted copy (search redone). Returns (stat, p, null_max). p=(1+#null>=obs)/(1+nperm)."""
    o=observed_fn(); null=np.array([null_fn(rng) for _ in range(nperm)])
    return o, (1+np.sum(null>=o))/(1+nperm), float(null.max())
def write_manifest(path, table, script, inputs, params=None):
    """Append one provenance record: output table, generating script (with md5), inputs, params, UTC time."""
    rec=dict(table=table, script=script, script_md5=hashlib.md5(open(script,"rb").read()).hexdigest() if os.path.exists(script) else None, inputs=inputs, params=params or {}, utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
    with open(path,"a") as f: f.write(json.dumps(rec)+"\n")
