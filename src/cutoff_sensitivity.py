"""Cutoff sensitivity: metrics at 10, 13 and 16 Hz (paths point to the local raw data folders; edit before running)."""
import sys, glob, numpy as np, pandas as pd
sys.path.insert(0, "/home/claude/ep-throwing-biomech-pipeline")
import src.run_kinematics as rk
from src.io_c3d import read_c3d
from src.events import vertical_grf
rng=np.random.default_rng(1); out=[]
for s,a in {"S1":"R","S5":"R","S2":"L"}.items():
    files=[f for f in glob.glob(f"/home/claude/raw_{s.lower()}/{s}/*/{s}_DP_*_O.c3d")]
    for f in rng.choice(sorted(files),15,replace=False):
        folder=f.rsplit("/",1)[0]; st=read_c3d(rk.static_for(folder,"DP")); A=st["analog"]; L=st["analog_labels"]
        bw=float((vertical_grf(A[L.index("Fz1")])+vertical_grf(A[L.index("Fz2")])).mean())
        for fc in (10.0,13.0,16.0):
            rk.CUTOFF_HZ=fc
            try: m=rk.metrics_for(f,st,a,bw)
            except Exception: continue
            out.append(dict(subject=s,file=f,cutoff=fc,**{k:m[k] for k in ["mer_deg","peak_trunk_dps","peak_elbow_ext_dps","peak_elbow_varus_nm","peak_shoulder_ir_nm"]}))
df=pd.DataFrame(out); base=df[df.cutoff==13].set_index("file")
res={}
for fc in (10.0,16.0):
    x=df[df.cutoff==fc].set_index("file")
    res[fc]=((x.iloc[:,2:]-base.loc[x.index].iloc[:,2:])/base.loc[x.index].iloc[:,2:]*100).median().round(1)
print(pd.DataFrame(res))
pd.DataFrame(res).to_csv("/home/claude/ep-throwing-biomech-pipeline/results/cutoff_sensitivity.csv")
