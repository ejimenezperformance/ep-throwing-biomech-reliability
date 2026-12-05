"""Audit one subject folder: events and marker gaps in the start→release window.
Usage: python -m src.audit_subject data/raw/S1
"""
import sys, glob, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.io_c3d import read_c3d
rows=[]
for f in sorted(glob.glob("" + sys.argv[1] + "/*/*.c3d")):
    n=os.path.basename(f)
    if "static" in n: continue
    parts=n[:-4].split("_"); side, num, tag = parts[1], int(parts[2]), parts[3]
    d=read_c3d(f); L=d["labels"]; m=d["markers"]
    miss=np.isnan(m[:,:,0])
    ev=d["events"]
    fs_=ev.get("Foot Strike",[np.nan])[0]; rel=ev.get("Event",[np.nan])[0]
    # gaps restricted to FS->release window
    a=int(round(fs_*200)) if not np.isnan(fs_) else 0
    b=int(round(rel*200)) if not np.isnan(rel) else m.shape[0]-1
    w=miss[a:b+1]
    row=dict(session=os.path.basename(os.path.dirname(f)),side=side,num=num,tag=tag,frames=m.shape[0],
             fs=fs_,rel=rel,n_events=sum(len(v) for v in ev.values()))
    for k in ["RSHO","LSHO","C7","STRN","XIPH","RASI","LASI","RPSI","LPSI","R3MC","L3MC","RFR1","LFR1","LHEL","RHEL"]:
        row["gap_"+k]=round(w[:,L.index(k)].mean()*100,1) if k in L else None
    rows.append(row)
df=pd.DataFrame(rows); df.to_csv("results/audit_" + os.path.basename(sys.argv[1]) + ".csv",index=False)
print(len(df), "trials"); print(df.tag.value_counts().to_dict()); print(df.groupby("side").size().to_dict())
print("missing FS:",df.fs.isna().sum()," missing release:",df.rel.isna().sum())
print("FS->release ms median", ((df.rel-df.fs)*1000).median(), "range", ((df.rel-df.fs)*1000).min(), ((df.rel-df.fs)*1000).max())
g=[c for c in df.columns if c.startswith("gap_")]
print(df[g].describe().loc[["mean","50%","max"]].round(1).T)
print("trials with any key marker >20% missing in window (DP):", (df[df.side=="DP"][g]>20).any(axis=1).sum(), "of", (df.side=="DP").sum())
