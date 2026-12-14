"""408: patcher -> autosomal Fig 2 draft copies (new names; locked/draft originals untouched)."""
import os,re
os.chdir(os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/"))
def rd(f):return open(f).read()
def sub(s,a,b,n=1,tag=""):
    c=s.count(a)
    if c<1:print("MISSING",tag,repr(a[:70]));return s
    if n and c!=n:print("COUNT",tag,repr(a[:50]),c)
    return s.replace(a,b)
# A: funnel only
a=rd("385a_fig2s_ABC.py");a=a[:a.index("# examples B,C")]
a=sub(a,"int(CN.variable)","10975",tag="a");a=sub(a,"int(CN.detected)","4412",tag="a");a=sub(a,"int(CN.substantial)","900",tag="a")
a=sub(a,'(730,"testable","182 untestable','(723,"testable","177 untestable',tag="a");a=sub(a,'(N_REP,"replicated"','(685,"replicated"',tag="a")
a=sub(a,'(N_PASS,"SuSiE pass",str(N_RUN)+" run; repeat PIP > 0.95")','(512,"SuSiE pass","684 run; repeat PIP > 0.95")',tag="a")
a=sub(a,'"variable repeats"','"variable repeats (autosomal)"',tag="a");a=a.replace("fig2s_A.png","fig2s_A_auto.png")
open("408a_fig2s_A_auto.py","w").write(a)
# F-I chain
b=rd("385b_fig2s_HK_features.py")
b=sub(b,"ass=t[(t.nd>=4)];","ass=t[(t.nd>=4)];_det=set(pd.read_csv(C+'fig2_funnel_detected_INTERNAL.csv').idx.astype(int));_bd=[l.split(chr(9))[0] for l in open(IN+'trgt_v2/adv12034.trgt.bed')];ass=ass[ass.idx.astype(int).isin(_det)&ass.idx.astype(int).map(lambda i:_bd[i] not in ('chrX','chrY','chrM'))];",tag="b")
b=sub(b,"assert len(ass)==11258","assert len(ass)==4412",tag="b");b=b.replace("fig2s_HK","fig2sa_HK")
open("408b_fig2s_HK_features_auto.py","w").write(b)
c=rd("385c_fig2s_HK_three.py").replace("385b_fig2s_HK_features.py","408b_fig2s_HK_features_auto.py").replace("fig2s_HK","fig2sa_HK");open("408c_fig2s_HK_three_auto.py","w").write(c)
d=rd("385d_fig2s_HK_rows.py").replace("fig2s_HK","fig2sa_HK");open("408d_fig2s_HK_rows_auto.py","w").write(d)
for fn in ("408c_fig2s_HK_three_auto.py","408d_fig2s_HK_rows_auto.py"):
    print("==",fn)
    for i,l in enumerate(rd(fn).split("\n")):
        if re.search(r"11,258|11258|692|variable repeats|Variable repeats|lead SNP|\b466\b|\b230\b|\b231\b|savefig|label~|label=",l):print(i,l[:330])