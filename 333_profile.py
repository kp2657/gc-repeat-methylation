import sys,time,cProfile,pstats,io
sys.argv=["331","0","1"]
src=open("331_scan_call.py").read();src=src[:src.index("rows=[]")];exec(src)
import pandas as pd
for j in [1409,3768]+list(rnd[:3]):
    t0=time.time();pr=cProfile.Profile();pr.enable();r=one(j);pr.disable()
    st=io.StringIO();pstats.Stats(pr,stream=st).sort_stats("cumulative").print_stats(9);txt=[l for l in st.getvalue().split("\n") if "331" in l or "build_XY" in l or "matrix" in l or "scan" in l or "rankdata" in l or "choice" in l]
    print("WIN",j,round(time.time()-t0,1),"s nhap",r.get("nhap"),"gain_pers",r.get("gain_pers"),flush=True)
    print("\n".join(txt[:8]),flush=True)
print("DONE",flush=True)
