import os
HERE=os.path.dirname(os.path.abspath(__file__))+"/"
IN=HERE+"inputs/"
OUT=HERE+"outputs/"
for _d in ("fig1","tables","figs"): os.makedirs(OUT+_d,exist_ok=True)

THRESH=5  # outlier multiple: longest allele >= THRESH x p90 OR largest empty gap >= THRESH x bulk spread
MINFAR=1  # no minimum: any allele >= THRESH x p90 or beyond a gap >= THRESH x bulk spread makes an outlier call (decision 2026-12-02)
MINLEN=4  # minimum number of distinct allele lengths (repeat units, all alleles pooled) for a locus to count as variable
