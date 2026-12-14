Fig 3 caller chain (vendored unchanged from pipeline/, 2026-12-14).
Order: 404/404r de novo window -> 406/406r best-of-3 -> 407_fullscan (sharded, SHARD/NSHARD env) -> 410_load407 + 412_collate407 -> 430_fs_tailscan (sharded) -> 431_final_lengths -> 432_susie_tailscan (needs 344 + 108b4).
NOT YET RE-POINTED TO THE NEW LOCI. These scripts read ~/paired2_all.pkl (paired per-person allele length + CpG methylation arrays) and trgt_parsed/long_len_loci_major.npy, which exist only for the old 12,034 loci, and they os.chdir into the main pipeline folder.
Blocker for any new locus: the per-allele methylation extraction from the All of Us BAMs (builds paired2_all.pkl) has not been run for loci outside the old 12,034.
