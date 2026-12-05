"""Winter residual analysis across subjects (paths point to the local raw data folders; edit before running)."""
import sys, glob, os, numpy as np, pandas as pd
sys.path.insert(0, "/home/claude/ep-throwing-biomech-pipeline")
from src.io_c3d import read_c3d
from src.signal_processing import residual_analysis
arm={"S1":"R","S2":"L","S3":"R","S5":"R","S6":"R","S7":"R"}
groups={"hand":["{a}3MC","{a}5MC"],"forearm":["{a}FR1","{a}FR3"],"upper_arm":["{a}UP1","{a}UP3"],"trunk":["C7","STRN"],"pelvis":["LASI","RASI"]}
rng=np.random.default_rng(0); rows=[]
for s,a in arm.items():
    fs=[f for f in glob.glob(f"/home/claude/raw_{s.lower()}/{s}/*/{s}_DP_*.c3d") if "_W" not in f]
    for f in rng.choice(sorted(fs), 12, replace=False):
        d=read_c3d(f); L=d["labels"]; M=d["markers"]; ev=d["events"]
        try:
            i0=int(round(ev["Foot Strike"][0]*200)); i1=int(round(ev["Foot Off"][0]*200))
        except KeyError: continue
        for g,ms in groups.items():
            for mk in ms:
                mk=mk.format(a=a)
                if mk not in L: continue
                for c in range(3):
                    x=M[i0:i1+1,L.index(mk),c]
                    if np.isnan(x).any() or len(x)<60: continue
                    fc,_,_=residual_analysis(x,200.0)
                    rows.append(dict(subject=s,group=g,marker=mk,axis=c,cutoff=fc))
df=pd.DataFrame(rows); df.to_csv("/home/claude/ep-throwing-biomech-pipeline/results/residual_analysis.csv",index=False)
print(df.groupby("group").cutoff.describe()[["count","25%","50%","75%"]])
print(df.groupby(["group","subject"]).cutoff.median().unstack().round(1))
