#!/usr/bin/env python3
"""Stage 00a: build the TRGT-style screening BED (col 4 carries MOTIFS=) from the genotyping locus table.
Why: 00r_fig1_screen_robust2.py reads the motif length from col 4 (MOTIFS=...). The genotyped-locus table pilot/gc_rich_mappable_loci.bed (101,019 rows in the current universe; earlier 89,841; same row order as the a1/a2 genotype arrays, verified by exact reproduction of screen_all_robust2.csv on 2026-12-17) holds the motif in column 5.
Usage: python 00a_make_screen_bed.py IN_BED OUT_BED   (inputs registered in config/config_inputs.py as gc_rich_mappable_loci_bed)"""
import sys
n=0
with open(sys.argv[1]) as f, open(sys.argv[2],"w") as o:
    for ln in f:
        t=ln.rstrip("\n").split("\t")
        o.write("\t".join([t[0],t[1],t[2],"ID="+t[3]+";MOTIFS="+t[4]+";STRUC=("+t[4]+")n"])+"\n"); n+=1
print("rows",n)
