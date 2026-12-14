"""326: window-scan long-vs-common methylation shift test (frozen 2026-12-09). No allele calls.
long = len >= 1.5*mode; common = 0.75*mode..1.25*mode; need >=20 long haps, >=3 persons. Windows: widths 5,8,12 CpGs, hap observed >=60% of CpGs in window.
Stat per window = mean(s_long) - mean(s_common) on ancestry-centred s (centred by ancestry mean of common alleles). Gain = max over windows, loss = max of -shift.
Null: permute long/common labels within ancestry, redo the whole scan. B=500. Output one row per locus, written incrementally."""
import os,sys,numpy as np,pandas as pd
src=open("312_fig3_examples.py").read();src=src[:src.index("from matplotlib.colors")];exec(src)
B=500;rs=np.random.default_rng(11)
J=pd.read_csv(CA+"jadhav_route_M_check_INTERNAL.csv");J=J[J.idx.notna()];jid=sorted(set(J.idx.astype(int)))
en2=pd.read_csv(CA+"enrich135_all_INTERNAL.csv");r2=np.random.default_rng(7);neg=[int(i) for i in r2.choice(en2[(en2.bh>0.5)].idx.values,60,replace=False)]
OUT=CA+"shift_scan_INTERNAL.csv"
def scan(j):
    uh,up,f,hg,isal=matrix(j);ix,X,Y=b.build_XY(j);L={}
    for k,p in enumerate(ix):
        for h in (0,1): L[int(p)*2+h]=X[k,h]
    ln=np.array([L.get(int(h),np.nan) for h in uh]);okh=np.isfinite(ln)&(ln>0)
    uh,f,hg,ln=uh[okh],f[okh],np.asarray(hg)[okh],ln[okh];pe=uh//2
    v,cn=np.unique(np.round(ln,1),return_counts=True);mode=v[np.argmax(cn)]
    lg=ln>=1.5*mode;cm=(ln>=0.75*mode)&(ln<=1.25*mode)
    if lg.sum()<20 or len(set(pe[lg]))<3 or cm.sum()<100: return {"idx":j,"mode":mode,"nlong":int(lg.sum()),"skip":1}
    use=lg|cm;f=f[use];lgu=lg[use];g=hg[use];pe2=pe[use];nC=f.shape[1];cols=[];wins=[]
    for w in (5,8,12):
        for a in range(0,nC-w+1):
            blk=f[:,a:a+w];obs=np.isfinite(blk).mean(1);s=np.where(obs>=0.6,np.nanmean(np.where(np.isfinite(blk),blk,np.nan),axis=1),np.nan);cols.append(s);wins.append((a,a+w-1))
    S=np.array(cols).T;ng=len(np.unique(g))
    # centre by ancestry mean of common
    Sc=S.copy()
    for gg in np.unique(g):
        m=(g==gg)&(~lgu);mu=np.nanmean(S[m],axis=0);Sc[g==gg]=S[g==gg]-mu
    V=np.isfinite(Sc);Z=np.where(V,Sc,0.0)
    def stat(lab):
        nl=(V&lab[:,None]).sum(0);nc=(V&~lab[:,None]).sum(0);sl=(Z*lab[:,None]).sum(0);sc=(Z*(~lab)[:,None]).sum(0)
        okw=(nl>=10)&(nc>=50);d=np.where(okw,sl/np.maximum(nl,1)-sc/np.maximum(nc,1),np.nan);return d
    d0=stat(lgu)
    if not np.isfinite(d0).any(): return {"idx":j,"mode":mode,"nlong":int(lg.sum()),"skip":2}
    og=np.nanmax(d0);ol=np.nanmax(-d0);wg=int(np.nanargmax(d0));wl=int(np.nanargmax(-d0))
    gm=[np.where(g==gg)[0] for gg in np.unique(g)];cg=0;cl=0
    for _ in range(B):
        lab=np.zeros(len(lgu),bool)
        for ii in gm:
            k=int(lgu[ii].sum())
            if k: lab[rs.choice(ii,k,replace=False)]=True
        d=stat(lab)
        if np.isfinite(d).any():
            cg+=np.nanmax(d)>=og;cl+=np.nanmax(-d)>=ol
    return {"idx":j,"mode":mode,"nlong":int(lg.sum()),"npers":len(set(pe[lg])),"ncommon":int(cm.sum()),"gain":round(float(og),3),"gain_win":"%d-%d"%wins[wg],"gain_pos":"%d-%d"%(up[wins[wg][0]],up[wins[wg][1]]),"p_gain":(1+cg)/(1+B),"loss":round(float(ol),3),"loss_win":"%d-%d"%wins[wl],"loss_pos":"%d-%d"%(up[wins[wl][0]],up[wins[wl][1]]),"p_loss":(1+cl)/(1+B),"skip":0}
rows=[]
for tag,lst in (("jadhav",jid),("neg",neg)):
    for j in lst:
        try: r=scan(j)
        except Exception as e: r={"idx":j,"skip":9,"err":repr(e)[:60]}
        r["set"]=tag;rows.append(r);pd.DataFrame(rows).to_csv(OUT,index=False);print(tag,j,{k:r.get(k) for k in ("nlong","gain","p_gain","loss","p_loss","skip")},flush=True)
print("DONE",len(rows))
