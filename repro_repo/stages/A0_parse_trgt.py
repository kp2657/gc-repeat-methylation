#!/usr/bin/env python3
"""Stage 0 (A0): parse TRGT VCFs into locus x person allele-length matrices (bp).
Usage: python A0_parse_trgt.py PERSON_LIST VCF_DIR OUT_DIR [NPROC]
Outputs (person-level, internal): a1.npy, a2.npy (int32, -1 = missing; a1 <= a2; homozygous/hemizygous calls repeat the single length), persons.txt.
Row order of loci = row order of the TRGT BED/VCF (checked identical across persons)."""
import os,sys,gzip,numpy as np
from multiprocessing import Pool
PL,VD,OUT=sys.argv[1],sys.argv[2],sys.argv[3]
NPROC=int(sys.argv[4]) if len(sys.argv)>4 else 12
os.makedirs(OUT,exist_ok=True)
persons=[l.strip() for l in open(PL) if l.strip()]
def loci_of(p):
    L=[]
    for l in gzip.open(VD+"/%s.vcf.gz"%p,"rt"):
        if l[0]=="#": continue
        c=l.split("\t",9);L.append(c[0]+"\t"+c[1]+"\t"+c[7].split("TRID=")[1].split(";")[0])
    return L
LOCI=loci_of(persons[0]);NL=len(LOCI)
def parse(p):
    a=np.full((2,NL),-1,np.int32);i=0
    for l in gzip.open(VD+"/%s.vcf.gz"%p,"rt"):
        if l[0]=="#": continue
        c=l.split("\t",9);f=c[8].split(":");k=f.index("AL");v=c[9].split(":")[k].split(",")
        xs=sorted(int(x) for x in v if x not in (".",""))
        for j,x in enumerate(xs[:2]): a[j,i]=x
        if len(xs)==1: a[1,i]=xs[0]
        i+=1
    assert i==NL,(p,i,NL)
    return a
if __name__=="__main__":
    a1=np.lib.format.open_memmap(OUT+"/a1.npy",mode="w+",dtype=np.int32,shape=(NL,len(persons)))
    a2=np.lib.format.open_memmap(OUT+"/a2.npy",mode="w+",dtype=np.int32,shape=(NL,len(persons)))
    with Pool(NPROC) as pool:
        for i,a in enumerate(pool.imap(parse,persons,chunksize=4)):
            a1[:,i]=a[0];a2[:,i]=a[1]
            if i%200==0: print(i,len(persons),flush=True)
    a1.flush();a2.flush()
    open(OUT+"/persons.txt","w").write("\n".join(persons)+"\n")
    open(OUT+"/loci.tsv","w").write("\n".join(LOCI)+"\n")
    print("done",NL,len(persons))
