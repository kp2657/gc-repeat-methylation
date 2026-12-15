New-loci methylation extension (2026-12-14/15)
1. pilot/new_methyl: new1651.trgt.bed (444 variable + 1,215 outlier autosomal loci not in the old 12,034), new1651.scan.bed, roi_new.roi.tsv (flanks 1 kb each side only).
2. Scan: pilot/scripts/11_scan_v2.py scan (same scanner as the old loci; validated identical on 3 persons x old loci), 3 shards over 12,081 persons.
3. stages/20n_build_new_loci_arrays.py: per-haplotag arrays from scan rows (same layout as 20_build_cohort_arrays.py).
4. stages/99n_cpg_new_loci_fetch.py: per-CpG methylation (AoU pb-CpG-tools hap beds, +-1 kb), same method as archive/99_cpg_all_variable_fetch.py.
Raw data and arrays live in the workspace bucket under pilot/new_methyl/.
