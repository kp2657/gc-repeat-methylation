import pandas as pd
# 285: freeze allele classes. Rule 284 (scan FDR10 + valley cut on region mean).
# unassessed alleles are NOT folded into reference.
# Sub-threshold/intermediate and demoted alleles fold into reference. 5395 (graded, no valley) and 3083 (n too small) excluded.
d = pd.read_csv("outputs/cpg_all/rule284_alleles_INTERNAL.csv")
d = d[d.idx.isin([1802, 4370])].copy()
d["frozen_class"] = d.allele_class  # intermediates/demoted are already labelled reference by 284; unassessed stays unassessed
d.to_csv("outputs/cpg_all/alleles_frozen_INTERNAL.csv", index=False)
print(d.groupby(["idx","allele_class","frozen_class"]).size())
print(d.groupby(["idx","frozen_class"]).size())
