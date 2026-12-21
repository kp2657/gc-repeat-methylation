"""trace_deps.py: static dependency trace. For target scripts, find scripts they exec/run and data files they mention; assign producers (scripts that mention the same file near a write); list raw roots (files with no producer)."""
import re,os,sys,json,glob
D=os.path.dirname(os.path.abspath(__file__))
FILE=re.compile(r"[\w./\-]*?([\w\-]+\.(?:csv|pkl|npy|npz|txt|tsv|bed|json|parquet|vcf\.gz|png|pdf))")
SCR=re.compile(r"(\b\d{2,3}[a-z0-9_]*\.py)|\b(config|fontguard|utils)\.py")
def read(s):
    try:return open(os.path.join(D,s),errors="ignore").read()
    except Exception:return ""
def scripts_in(t):
    out=set()
    for m in re.finditer(r"([\w\-]+\.py)",t):out.add(m.group(1))
    return {s for s in out if os.path.exists(os.path.join(D,s))}
def files_in(t):
    return set(m.group(1) for m in FILE.finditer(t))
targets=sys.argv[1:]
seen={};q=list(targets)
while q:
    s=q.pop()
    if s in seen or not s.endswith(".py"):
        if s.endswith(".sh") and s not in seen:
            seen[s]=read(s);q+=list(scripts_in(seen[s]))
        continue
    t=read(s);seen[s]=t;q+=list(scripts_in(t))
writes={};reads={}
for s,t in seen.items():
    for l in t.split("\n"):
        fs=files_in(l)
        if not fs:continue
        if re.search(r"to_csv|savefig|\.save\(|np\.save|pickle\.dump|open\([^)]*[\"\x27]w|\.write\(|json\.dump|to_pickle|-o ",l):
            for f in fs:writes.setdefault(f,set()).add(s)
        else:
            for f in fs:reads.setdefault(f,set()).add(s)
roots=sorted(f for f in reads if f not in writes)
print(len(seen),"scripts;",len(reads),"files read;",len(writes),"files written;",len(roots),"roots")
json.dump(dict(scripts=sorted(seen),writes={k:sorted(v) for k,v in writes.items()},reads={k:sorted(v) for k,v in reads.items()},roots=roots),open(os.path.join(D,"outputs","dep_trace_%s.json"%os.path.basename(targets[0]).split(".")[0]),"w"),indent=1)
