#!/usr/bin/env python3
"""Fig 3 stage 30: haplotype-tagged read lengths at the locked outlier loci. One pass per person (pysam), every locus fetched from the indexed haplotagged BAM.
Per spanning read (MAPQ>=20, primary, aligned across repeat +-ANCH bp): HP tag (0 if untagged) and tract length in bp = query span between the two anchors minus 2*ANCH, found by walking the CIGAR (no per-base arrays, no methylation tags). Haplotype-resolved flank methylation comes from the packed pb-CpG-tools haplotype beds (stage 12a inputs), keyed by the same HP.
Env: F3_SEL (optional csv person,bed_idx from stage 29: only those loci are read), F3_OUT, F3_LOCI (csv bed_idx,chrom,start,end), F3_PERS (csv with person), F3_N (0=all), F3_SHARD, F3_NSH, F3_WORKERS. Out: F3_OUT/reads/<person>.tsv.gz (internal, never in git). Resumable."""
import os, time, pandas as pd, pysam
from concurrent.futures import ProcessPoolExecutor
E = os.environ; OUT = E["F3_OUT"]; ANCH = 30
os.makedirs(OUT + "/reads", exist_ok=True)
loci = pd.read_csv(E["F3_LOCI"])
SEL = None
if E.get("F3_SEL"):
    _s = pd.read_csv(E["F3_SEL"]); SEL = {int(k): set(v.bed_idx) for k, v in _s.groupby("person")}
LR = os.path.expanduser("~/workspace/vwb-aou-datasets-controlled-v9/v9/wgs/long_read/haplotagged_bams/")
def qat(rd, rpos):
    """query offset aligned at reference position rpos (first aligned base at or after rpos), or None"""
    rp = rd.reference_start; qp = 0
    for op, ln in rd.cigartuples:
        if op in (0, 7, 8):
            if rp + ln > rpos: return qp + max(rpos - rp, 0)
            rp += ln; qp += ln
        elif op in (1, 4): qp += ln
        elif op in (2, 3):
            if rp + ln > rpos: return qp
            rp += ln
    return None
def scan(p):
    outf = OUT + "/reads/%s.tsv.gz" % p
    if os.path.exists(outf): return p, -1, 0
    path = LR + "%s.bam" % p
    if not os.path.exists(path): return p, -2, 0
    t0 = time.time(); af = pysam.AlignmentFile(path, "rb"); rows = []
    L = loci if SEL is None else loci[loci.bed_idx.isin(SEL.get(int(p), set()))]
    for r in L.itertuples():
        S, Ee = int(r.start), int(r.end)
        try: it = af.fetch(r.chrom, S - 5, Ee + 5)
        except Exception: continue
        for rd in it:
            if rd.is_secondary or rd.is_supplementary or rd.is_unmapped or rd.mapping_quality < 20: continue
            if rd.reference_start > S - ANCH or rd.reference_end < Ee + ANCH: continue
            ql = qat(rd, S - ANCH); qr = qat(rd, Ee + ANCH)
            if ql is None or qr is None or qr <= ql: continue
            hp = rd.get_tag("HP") if rd.has_tag("HP") else 0
            rows.append((int(r.bed_idx), int(hp), int(qr - ql) - 2 * ANCH, rd.mapping_quality))
    pd.DataFrame(rows, columns=["bed_idx", "hp", "tract_bp", "mapq"]).to_csv(outf, sep="\t", index=False)
    return p, len(rows), round(time.time() - t0, 1)
if __name__ == "__main__":
    pers = pd.read_csv(E["F3_PERS"]).person.astype(str).tolist()
    n = int(E.get("F3_N", 0)); pers = pers[int(E.get("F3_SHARD", 0))::int(E.get("F3_NSH", 1))]
    if n: pers = pers[:n]
    with ProcessPoolExecutor(int(E.get("F3_WORKERS", 4))) as ex:
        for k, res in enumerate(ex.map(scan, pers)):
            if k % 20 == 0 or res[1] < 0: print(k, res, flush=True)
    print("STAGE30 DONE", flush=True)
