import csv,gzip,hashlib,json,time,shutil
from collections import defaultdict
from pathlib import Path
P=Path("PHASE3L"); ev=P/"evidence"
def read(p):
 with p.open(encoding="utf-8-sig",newline="") as f:return list(csv.DictReader(f,delimiter="\t"))
def sha(p):
 with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def write(p,arr):
 with p.open("w",encoding="utf-8",newline="") as f:
  names=list(dict.fromkeys(k for r in arr for k in r))
  w=csv.DictWriter(f,fieldnames=names,delimiter="\t",lineterminator="\n")
  w.writeheader();w.writerows(arr)
for _ in range(240):
 if (ev/"output_verification.tsv").is_file():break
 time.sleep(2)
q=read(ev/"output_verification.tsv")
assert len(q)==2 and all(r["verification"]=="PASS" and int(r["n_SNP"])==1124348 for r in q)
assert all(sha(P/r["file"])==r["sha256"] for r in q)
b=read(ev/"batch_manifest.tsv")
assert len(b)==69 and all(r["reused"]=="True" for r in b)
assert sum(int(r["rows"]) for r in b)==1124348
assert all(int(r["n_invalid_input"])==0 and int(r["conditional_phi_nonpositive"])==0 for r in b)
meta=read(Path("PHASE3K/PHASE3K_FACTOR_GWAS_QC.tsv"))
by={int(r["factor"]):r for r in meta}
groups={"PRIMARY":list(range(1,9))+[10],
 "EXPLORATORY_CALIBRATED_BUT_UNSTABLE":[9,11,17],
 "EXPLORATORY_STABLE_BUT_UNCALIBRATED":[12],
 "EXPLORATORY_UNCALIBRATED_AND_UNSTABLE":[13,14,15,16]}
levels={"PRIMARY":"confirmatory only within the prespecified Phase 3L primary family; frozen technical calibration",
 "EXPLORATORY_CALIBRATED_BUT_UNSTABLE":"exploratory association allowed; axis stability insufficient",
 "EXPLORATORY_STABLE_BUT_UNCALIBRATED":"descriptive/sensitivity only; conditional-null calibration failed",
 "EXPLORATORY_UNCALIBRATED_AND_UNSTABLE":"descriptive/sensitivity only; axis stability and calibration insufficient"}
files={r["file"]:r for r in q}
base="SNP,CHR,BP,A1,A2,conditional_Phi_margin,EAF_spread"
rec=[]
for group,ids in groups.items():
 for i in ids:
  z=by[i]; primary=group=="PRIMARY"
  want=(primary or i==12,primary or i in [9,11,17])
  assert (z["stable_axis"]=="TRUE",z["effect_pass"]=="TRUE")==want
  path=f"PHASE3L_{'PRIMARY' if primary else 'EXPLORATORY'}_GWAS.tsv.gz"
  v=files[path]
  rec.append(dict(entry_type="factor",factor=f"F{i}",group=group,evidence_level=levels[group],stable_axis=want[0],
    effect_calibration=want[1],interpretation="primary genome-wide and global BH" if primary else levels[group],
    file=str((P/path).resolve()),n_SNP=v["n_SNP"],bytes=v["bytes"],sha256=v["sha256"],
    columns=base+f",F{i}_BETA,F{i}_SE,F{i}_P"+(f",F{i}_BH" if primary else ""),scope="HM3",
    Q_SNP="FALSE",effective_N="not estimated",state="VERIFIED_SHA256_LOCAL_ONLY"))
rec.extend([dict(entry_type="stage",scope="HM3",n_SNP=1124348,state="COMPLETE_69_BATCHES_REUSED_AND_VERIFIED",
    evidence_level="84 observed traits; fixed P84 C, 17 jointly fitted dependencies verified in pilot",
    Q_SNP="FALSE",effective_N="not estimated"),
    dict(entry_type="stage",scope="FULL_COMMON_QC",state="DEFERRED_AFTER_HM3_QC",
    evidence_level="HM3 primary signal coverage already interpretable; non-HM3 input/LD coverage and calibration require separate validation",
    Q_SNP="FALSE",effective_N="not estimated")])
write(P/"PHASE3L_GWAS_MANIFEST.tsv",rec)
a=[read(r)[0] for r in sorted((P/"objects/input").glob("*.qc.tsv"))]
assert len(a)==84 and all(int(t["invalid_or_missing"])==0 and int(t["sign_error"])==0 for t in a)
write(ev/"trait_alignment_QC.tsv",a)
raw=P/"objects/significant.tsv"
with gzip.open(ev/"significant_primary_hits.tsv.gz","wb",compresslevel=5) as f:
 with raw.open("rb") as r:shutil.copyfileobj(r,f)
s=read(P/"PHASE3L_LOCUS_SUMMARY.tsv")
resolved=defaultdict(set);gw=defaultdict(set);unresolved_gw=set()
for z in s:
 if int(z["n_P_le_5e_8"]):
  if z["LD_status"]!="LD_UNRESOLVED": resolved[z["locus_id"]].add(z["factor"])
  else:unresolved_gw.add(z["locus_id"])
  gw[z["locus_id"]].add(z["factor"])
m=dict(n_GW_groups=len(gw),n_GW_resolved_clumps=len(resolved),n_GW_unresolved=len(unresolved_gw),
   n_GW_resolved_multi_factor=sum(len(t)>1 for t in resolved.values()))
(ev/"GWS_clump_counts.json").write_text(json.dumps(m,indent=2)+"\n")
print(m)
print("17 fixed eligibility records and both complete local SHA-256 results verified")
