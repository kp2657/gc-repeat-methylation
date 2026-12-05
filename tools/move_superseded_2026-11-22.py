import os,hashlib,shutil,time
H=os.path.expanduser("~"); R=H+"/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/"; A=R+"_archive/2026-11-22_fig1_cleanup/"; os.makedirs(A,exist_ok=True)
MOVES=[(H+"/clust/pipeline","clust_pipeline_dev"),(H+"/clust/fig1","clust_fig1_dev"),(H+"/clust/tables","clust_tables_dev"),
 (H+"/clust/union_outlier_calls_v3.csv","clust_misc/union_outlier_calls_v3.csv"),(H+"/clust/gap_ratio_up_low.csv","clust_misc/gap_ratio_up_low.csv"),
 (H+"/clust/class_1kb_by_set_v2.json","clust_misc/class_1kb_by_set_v2.json"),(H+"/clust/class_1kb_by_set_v3.json","clust_misc/class_1kb_by_set_v3.json"),
 (R+"pilot/figs/figS1_locus_class_within_1kb.png","pilot_figs/figS1_locus_class_within_1kb.png"),(R+"pilot/figs/figS1_locus_class_within_1kb.pdf","pilot_figs/figS1_locus_class_within_1kb.pdf")]
sha=lambda p: hashlib.sha256(open(p,"rb").read()).hexdigest()
rows=["original\tnew\tbytes\tsha256"]
for src,rel in MOVES:
    if not os.path.exists(src): rows.append(src.replace(H,"~")+"\t(absent)\t\t"); continue
    dst=A+rel; os.makedirs(os.path.dirname(dst),exist_ok=True); assert not os.path.exists(dst),dst
    files=[src] if os.path.isfile(src) else [os.path.join(r,f) for r,_,fs in os.walk(src) for f in fs if "__pycache__" not in r]
    info=[(f,os.path.getsize(f),sha(f)) for f in files]
    shutil.move(src,dst)
    for f,sz,h in info: rows.append("%s\t%s\t%d\t%s"%(f.replace(H,"~"),(dst+f[len(src):]).replace(R,"census/"),sz,h))
open(A+"MOVED.tsv","w").write("\n".join(rows)+"\n"); print(len(rows)-1,"files recorded"); print(os.listdir(A))