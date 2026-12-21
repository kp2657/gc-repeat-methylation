import os,sys; HERE=os.path.dirname(os.path.abspath(__file__))+"/"; sys.path.insert(0,HERE); from config import IN,OUT
# 09: promoter / CpG-island INTERSECTION for every GC-rich locus (hg38).
# Promoter = RefSeq Curated NM_ transcript TSS -1000/+100 bp, strand-aware (EPD convention); island = UCSC cpgIslandExt interval.
# "intersect" = locus interval overlaps the window / island by >= 1 bp.
import os,gzip,numpy as np,pandas as pd
H=os.path.expanduser("~"); C=OUT
g=pd.read_csv(IN+"build/gcrich_loci.tsv.gz",sep=chr(9),usecols=["chrom","start_0based","end_1based"]).drop_duplicates()
isl=pd.read_csv(IN+"cpgIslandExt.txt.gz",sep=chr(9),header=None,usecols=[1,2,3],names=["chrom","s","e"])
cols=["bin","name","chrom","strand","txs","txe"]
rs=pd.read_csv(IN+"ncbiRefSeqCurated.txt.gz",sep=chr(9),header=None,usecols=range(6),names=cols); rs=rs[rs.name.str.startswith("NM_")]
plus=rs.strand=="+"; rs["ps"]=np.where(plus,rs.txs-1000,rs.txe-101); rs["pe"]=np.where(plus,rs.txs+101,rs.txe+1000)
def merged(df,a,b):
    out={}
    for c,x in df.groupby("chrom"):
        x=x.sort_values(a); s=x[a].values; e=x[b].values; ms=[];me=[]
        for i in range(len(s)):
            if ms and s[i]<=me[-1]: me[-1]=max(me[-1],e[i])
            else: ms.append(s[i]); me.append(e[i])
        out[c]=(np.array(ms),np.array(me))
    return out
def hit(gc,gs,ge,iv):
    r=np.zeros(len(gs),bool)
    for c in np.unique(gc):
        if c not in iv: continue
        k=gc==c; ms,me=iv[c]; j=np.searchsorted(ms,ge[k],side="left")-1   # last interval starting before locus end
        ok=j>=0; jj=np.clip(j,0,None); r[np.where(k)[0]]=ok&(me[jj]>gs[k])
    return r
gc=g.chrom.values; gs=g.start_0based.values; ge=g.end_1based.values
g["island_intersect"]=hit(gc,gs,ge,merged(isl,"s","e")); g["promoter_intersect"]=hit(gc,gs,ge,merged(rs,"ps","pe"))
os.makedirs(C+"fig1",exist_ok=True); g.to_csv(C+"fig1/locus_promoter_island.csv",index=False)
print(len(g),"island",int(g.island_intersect.sum()),"promoter",int(g.promoter_intersect.sum()),"both",int((g.island_intersect&g.promoter_intersect).sum()))