"""Stage 11: verify the genome count printed on Fig 1 panel A (NP in 03k = lines of persons.txt in the allele-array folder).
Usage: python 11_verify_genome_count.py [A0_DIR]   (default ~/a0_full/a0 : TRGT 5.1.0 full-cohort parsed arrays a1.npy, a2.npy, persons.txt)
Output: stages/outputs/tables/fig1_genome_count.txt, fig1_genome_count.manifest.json"""
import os, sys, json, hashlib, datetime
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
A0 = sys.argv[1] if len(sys.argv) > 1 else os.path.expanduser("~/a0_full/a0")
OUTD = HERE + "/outputs/tables/"
os.makedirs(OUTD, exist_ok=True)
ids = [l.strip() for l in open(A0 + "/persons.txt") if l.strip()]
a1 = np.load(A0 + "/a1.npy", mmap_mode="r")
a2 = np.load(A0 + "/a2.npy", mmap_mode="r")
lines = ["persons.txt lines: %d" % len(ids), "unique person ids: %d" % len(set(ids)),
         "a1 shape (loci, persons): %s" % (a1.shape,), "a2 shape: %s" % (a2.shape,),
         "Fig 1 panel A prints: 12,050",
         "match: %s" % (len(ids) == 12050 and a1.shape[1] == len(ids) and a2.shape[1] == len(ids) and len(set(ids)) == len(ids))]
open(OUTD + "fig1_genome_count.txt", "w").write(chr(10).join(lines) + chr(10))
print(chr(10).join(lines))
man = {"script": os.path.basename(__file__), "script_md5": hashlib.md5(open(__file__, "rb").read()).hexdigest(),
       "inputs": [A0 + "/persons.txt", A0 + "/a1.npy", A0 + "/a2.npy"], "utc": datetime.datetime.now(datetime.timezone.utc).isoformat()}
open(OUTD + "fig1_genome_count.manifest.json", "w").write(json.dumps(man) + chr(10))
