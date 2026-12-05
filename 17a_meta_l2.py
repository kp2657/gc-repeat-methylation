# 13b: cross-ancestry replication of the allele-level length-methylation slopes (outputs of 13), plus fixed-effect meta-analysis and heterogeneity.
# Effect scale: eff = beta (methylation fraction per repeat unit) x (p95-p05 of allele length in that group) = methylation change across the observed length range. Discovery: |z|>=4 and |eff|>=0.02 in group X; replication in group Y: same sign, and same sign with |z|>=1.96.
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__))+"/"; sys.path.insert(0,HERE); from config import IN,OUT
import numpy as np,pandas as pd
d=pd.read_csv(OUT+"fig1/allele_anc_all_l2.csv"); n0=len(d); d=d[np.isfinite(d.z)&(d.se>0)].copy(); print("rows",n0,"finite",len(d)); d["rng"]=(d.len_p95-d.len_p05).clip(lower=1e-9); d["eff"]=d.beta*d.rng; G=["afr","eur","amr","eas","sas"]
W={k:d.pivot(index="idx",columns="anc",values=k).reindex(columns=G) for k in ("z","eff","beta","se","rng","n_al")}
print("loci with a fit in k groups:",d.groupby("idx").anc.nunique().value_counts().sort_index().to_dict())
tot=[]; print("discovery X -> replication Y (loci tested in both):")
for X in G:
    for Y in G:
        if X==Y: continue
        m=W["z"][X].notna()&W["z"][Y].notna(); zx=W["z"][X][m]; ex=W["eff"][X][m]; zy=W["z"][Y][m]; ey=W["eff"][Y][m]
        for lab,dis in (("floor",(zx.abs()>=4)&(ex.abs()>=0.02)),("any z>=4",(zx.abs()>=4))):
            k=int(dis.sum())
            if k<25: continue
            same=(np.sign(ex[dis])==np.sign(ey[dis])); sig=same&(zy[dis].abs()>=1.96); tot.append((X,Y,lab,k,same.mean(),sig.mean()))
            if lab=="floor": print("  %s->%s: discovered %4d | same sign %.3f | same sign and |z|>=1.96 %.3f | median |eff| in Y %.3f"%(X,Y,k,same.mean(),sig.mean(),ey[dis].abs().median()))
t=pd.DataFrame(tot,columns=["X","Y","rule","k","same","sig"]); print(t.groupby("rule").apply(lambda g: pd.Series(dict(pairs=len(g),k_total=int(g.k.sum()),same_weighted=float((g.same*g.k).sum()/g.k.sum()),sig_weighted=float((g.sig*g.k).sum()/g.k.sum())))).to_string()); print("null expectation: same sign 0.50, same sign and |z|>=1.96 0.025")
# meta-analysis across groups
b=W["beta"]; s=W["se"]; w=1/s**2; k=b.notna().sum(axis=1); bm=(w*b).sum(axis=1)/w.sum(axis=1); sm=1/np.sqrt(w.sum(axis=1)); Q=(w*(b.sub(bm,axis=0))**2).sum(axis=1); I2=((Q-(k-1))/Q).clip(lower=0).where(k>=2)
rm=W["rng"].median(axis=1); M=pd.DataFrame(dict(k=k,beta_m=bm,se_m=sm,z_m=bm/sm,Q=Q,I2=I2,eff_m=bm*rm)); M=M[M.k>=2]
zz=W["z"]; strong=(zz.abs()>2); pos=((zz>2)&strong).sum(axis=1); neg=((zz<-2)&strong).sum(axis=1); M["agree"]=((pos==0)|(neg==0))&((pos+neg)>=2); M["n_sig"]=(pos+neg).reindex(M.index)
print("meta loci (>=2 groups):",len(M),"| median I2 %.2f | |z_m|>=5: %d | and eff_m>=0.02: %d"%(M.I2.median(),(M.z_m.abs()>=5).sum(),((M.z_m.abs()>=5)&(M.eff_m.abs()>=0.02)).sum()))
cons=M[(M.z_m.abs()>=5)&(M.eff_m.abs()>=0.02)&(M.I2<0.5)&M.agree&(M.k>=3)]; print("consistent across ancestries (k>=3 groups, |z_m|>=5, |eff_m|>=0.02, I2<0.5, all significant groups same sign):",len(cons),"| positive %d negative %d"%((cons.beta_m>0).sum(),(cons.beta_m<0).sum()))
bed=[l.rstrip().split(chr(9)) for l in open(IN+"trgt_v2/adv12034.trgt.bed")]; mot=[x[3].split("MOTIFS=")[1].split(";")[0].split(",")[0] for x in bed]
top=cons.reindex(cons.z_m.abs().sort_values(ascending=False).index).head(15)
for j,r in top.iterrows(): print("  idx%-6d %s:%s %-10s k=%d z_m %+6.1f eff_m %+.3f I2 %.2f"%(j,bed[j][0],bed[j][1],mot[j][:10],r.k,r.z_m,r.eff_m,r.I2))
th=pd.read_csv(OUT+"fig1/graded_threshold_test.csv"); hit=th[th.q_d002<0.05]; Mh=M.reindex(hit.idx.values); sg=np.sign(hit.eff2.values)
print("paired-test hits (delta 0.02, n %d): in meta %d | meta sign same %.3f | |z_m|>=5 %d | consistent set overlap %d"%(len(hit),Mh.z_m.notna().sum(),(np.sign(Mh.beta_m.values)[Mh.z_m.notna().values]==sg[Mh.z_m.notna().values]).mean(),(Mh.z_m.abs()>=5).sum(),len(set(hit.idx)&set(cons.index))))
M.to_csv(OUT+"fig1/allele_anc_meta_l2.csv"); t.to_csv(OUT+"fig1/allele_anc_replication_l2.csv",index=False); print("done")