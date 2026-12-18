"""00e_trgt_bed_new_loci.py -- stage 00e: TRGT locus file for the loci that still need genotyping (output of 00_locus_funnel.py).
Format identical to the earlier gc_loci.trgt.bed:  chrom  start  end  ID=<n>;MOTIFS=<motif>;STRUC=(<motif>)n
IDs: N<k> for new loci (k = row in loci_to_genotype.tsv, 0-based), C<k> for the concordance control (existing genotyped loci, k = row in the control list).
Also writes new_loci_index.tsv (ID, chrom, start, end, motif, LocusId) so parsed arrays can be aligned to this index.
Usage: python 00e_trgt_bed_new_loci.py FUNNEL_DIR OUT_DIR [N_CONTROL=150]
"""
import sys, os, pandas as pd
def main(fd, out, ncon=150):
    os.makedirs(out, exist_ok=True)
    new = pd.read_csv(os.path.join(fd, "loci_to_genotype.tsv"), sep="\t", dtype=str)
    fl = pd.read_csv(os.path.join(fd, "locus_flags.tsv"), sep="\t", dtype=str)
    con = fl[fl.already_genotyped == "True"].sample(n=int(ncon), random_state=20261218).reset_index(drop=True)
    rows = []
    for pref, df in (("N", new.reset_index(drop=True)), ("C", con)):
        for k, r in df.iterrows():
            m = r.ReferenceMotif
            rows.append((r.chrom, r.start_0based, r.end_1based, "%s%d" % (pref, k), m, r.LocusId))
    idx = pd.DataFrame(rows, columns=["chrom", "start", "end", "ID", "motif", "LocusId"])
    with open(os.path.join(out, "new_loci.trgt.bed"), "w") as f:
        for r in idx.itertuples():
            f.write("%s\t%s\t%s\tID=%s;MOTIFS=%s;STRUC=(%s)n\n" % (r.chrom, r.start, r.end, r.ID, r.motif, r.motif))
    idx.to_csv(os.path.join(out, "new_loci_index.tsv"), sep="\t", index=False)
    print("new loci %d ; control %d ; BED rows %d" % (len(new), len(con), len(idx)), flush=True); print("BED DONE")
if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], *(sys.argv[3:4] or [150]))
