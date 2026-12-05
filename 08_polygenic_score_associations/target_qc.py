from rescue_inputs import read,write,ROOT
import numpy as np
from collections import defaultdict
from pathlib import Path
vals=defaultdict(list)
T=ROOT/"PHASE3P_R/work/queries"
traits={}
for x in read("AUDIT/PAN_TARGET_OUTCOMES.tsv"):
    if x["status"]!="OK" or x["P_check"]!="1":continue
    f=float(x["EAF_A1"]); 
    if 0<f<1:vals[x["trait"]].append(float(x["SE_EUR"])*np.sqrt(float(x["N_EUR"])*2*f*(1-f)))
out=[]
for name,a in sorted(vals.items()):
    row=dict(trait=name,n_score_target_rows=len(a),SE_times_HWE_SD_sqrt_N_median=float(np.median(a)),
        SE_times_HWE_SD_sqrt_N_p05=float(np.quantile(a,.05)),SE_times_HWE_SD_sqrt_N_p95=float(np.quantile(a,.95)))
    ctrl=T/f"null_{name}.tsv"
    if ctrl.exists():
        zz=[(float(r["beta_ALT"])/float(r["SE_EUR"]))**2 for r in read(ctrl) if r["status"]=="OK" and r["P_check"]=="1"]
        if zz: row.update(n_reference=len(zz),median_Z2=float(np.median(zz)),proportion_chi2_gt_3p84=float(np.mean(np.array(zz)>3.841459)),reference_design="Selected for low discovery Z in prior INTERVAL analysis; descriptive only")
    out.append(row)
write("AUDIT/TARGET_SCALE_QC.tsv",out)
