from pathlib import Path
import os
import csv
import numpy as np
D=Path(os.environ.get("INTERVAL_ARTIFACT_ROOT", "data"))
FIG=Path(os.environ.get("INTERVAL_FIGURE_OUTPUT", "generated_figures"))
FIG.mkdir(parents=True, exist_ok=True)
SV=D/"Figure_2_to_6_and_Supp_1_to_4";UPDATE=SV
F=["F1","F2","F3","F4","F5","F6","F7","F8","F10"];FS=[f"F{i}" for i in range(1,18)]
def snap(name):
 with (SV/(name+".tsv")).open(encoding="utf-8-sig",newline="") as f:return list(csv.DictReader(f,delimiter="\t"))
def val(v):return float(v) if v not in ("","NA","NE","NaN","nan",None) else np.nan
def yes(v):return str(v).lower() in {"1","true","yes"}
