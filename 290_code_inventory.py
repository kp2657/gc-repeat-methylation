# 290 code inventory: for each script, files it writes and reads (by quoted names); lineage of a figure driver
import os,re,glob,sys,json
os.chdir(os.path.expanduser("~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline"))
TOK=re.compile(r"[\"']([A-Za-z0-9_./%{}-]+\.(?:csv|tsv|npy|npz|parquet|png|pdf|pkl|txt|json))[\"']")
W=re.compile(r"(to_csv|savefig|np\.save|save\(|to_parquet|open\([^)]*['\"]w|json\.dump|savez)")
info={}
for f in sorted(glob.glob("*.py")):
    s=open(f,errors="ignore").read();wr=set();rd=set()
    for line in s.split("\n"):
        toks=[os.path.basename(t) for t in TOK.findall(line)]
        if not toks: continue
        (wr if W.search(line) else rd).update(toks)
    imp=set(re.findall(r"spec_from_file_location\([^,]+,\s*[A-Za-z_]*\+?[\"']([0-9A-Za-z_]+\.py)",s))|set(re.findall(r"exec\(open\([^)]*?([0-9A-Za-z_]+\.py)",s))
    info[f]={"w":sorted(wr),"r":sorted(rd),"imp":sorted(imp)}
prod={}
for f,d in info.items():
    for t in d["w"]: prod.setdefault(t,set()).add(f)
def lineage(roots):
    keep=set();stack=list(roots)
    while stack:
        f=stack.pop()
        if f in keep or f not in info: continue
        keep.add(f)
        stack+=info[f]["imp"]
        for t in info[f]["r"]:
            for p in prod.get(t,()):
                if p not in keep: stack.append(p)
    return keep
json.dump({k:{a:list(b) for a,b in v.items()} for k,v in info.items()},open("outputs/code_inventory_290.json","w"))
roots=sys.argv[1:] if len(sys.argv)>1 else []
L=lineage(roots);print(len(L));print("\n".join(sorted(L)))
