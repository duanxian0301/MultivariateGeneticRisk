import os
import csv, hashlib, json
from pathlib import Path
import numpy as np
M=Path("PHASE3M")
W=M/"work"
def read(p):
    with open(p,encoding="utf-8-sig",newline="") as f: return list(csv.DictReader(f,delimiter="\t"))
def write(name, cols, rows):
    with (W/name).open("w",encoding="utf-8",newline="") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n"); w.writerow(cols); w.writerows(rows)
rs=[r for r in read("PHASE3L/PHASE3L_84_TRAIT_COMPARISON.tsv") if r["candidate_increment_in_scanned_span"]=="1"]
assert len(rs)==4
def key(x): return x.replace("-","_").replace("%","pct").replace("#","n").replace("+","plus")
m={key(r["trait_id"]):r for r in read("INTERVAL_99_DUAL_OUTPUT_MANIFEST.tsv")}
traits=[x["trait"] for x in read("PHASE3L/evidence/frozen_traits.tsv")]
assert len(traits)==84
ii=[]
for t in traits:
    r=m[t]
    p=Path("gwas_step2")/r["raw_file"]
    assert p.is_file() and p.stat().st_size==int(r["raw_bytes"])
    ii.append([t,str(p),r["kind"],r["raw_rows"]])
write("raw_inputs.tsv",["trait","path","kind","raw_rows"],ii)
windows=[]
for row in rs:
    k=row["locus_id"]; c=int(row["CHR"]); s=row["locus_lead_SNP"]; b=int(row["locus_lead_position"])
    windows.append([k,s,c,b,b-1000000,b+1000000,row["locus_effect_allele"],row["locus_other_allele"],row["gws_factors"]])
write("four_windows.tsv",["region","SNP","CHR","BP","start","end","A1","A2","factor"],windows)
prefix=Path(os.environ.get("INTERVAL_1KG_HM3_QCED_NOM", "references/1kg_hm3_QCed_noM"))
original=json.loads(Path("PHASE3L/evidence/locus_QC.json").read_text())["reference"]
for ext in (".bed",".bim",".fam"):
    p=prefix.with_suffix(ext)
    with p.open("rb") as f: assert hashlib.file_digest(f,"sha256").hexdigest() in original.values()
n=len(prefix.with_suffix(".fam").read_text().splitlines()); assert n==489
width=(n+3)//4; pos=[]
with prefix.with_suffix(".bim").open() as f:
    for i,line in enumerate(f):
        c,s,_,b,x,y=line.split(); c=int(c); b=int(b)
        for k,lead,chr,bp,l,h,*_ in windows:
            if c==chr and l<=b<=h: pos.append((i,k,s,b,x,y))
total=i+1
bed=np.memmap(prefix.with_suffix(".bed"),mode="r",offset=3,dtype=np.uint8,shape=(total,width))
code=np.array([0,np.nan,1,2]); sh=np.array([0,2,4,6],dtype=np.uint8)
def decode(index): return code[((bed[index,:,None]>>sh)&3).reshape(-1)[:n]]
comp=str.maketrans("ACGT","TGCA")
targets=[]
for k,s,c,b,l,h,a1,a2,f in windows:
    i,_,_,bb,x,y=next(r for r in pos if r[1:3]==(k,s)); assert b==bb
    if (x,y) not in {(a1,a2),(a2,a1)}:
        x=x.translate(comp); y=y.translate(comp)
    assert (x,y) in {(a1,a2),(a2,a1)} and {a1,a2} not in ({"A","T"},{"C","G"})
    lead=decode(i)
    if y!=a1: lead=2-lead
    for idx,_,sn,bp,ax,ay in (r for r in pos if r[1]==k):
        d=decode(idx); good=np.isfinite(d)&np.isfinite(lead); m=int(good.sum())
        if m<100 or np.std(d[good])==0 or np.std(lead[good])==0:continue
        r=float(np.corrcoef(d[good],lead[good])[0,1])
        if r*r>=.10:
            targets.append([k,sn,c,bp,ax,ay,m,format(r,".12g"),format(r*r,".12g")])
write("four_ld_proxies.tsv",["region","SNP","CHR","BP","BIM_A1","BIM_A2","paired_N","r_A2_vs_lead_A1","r2"],targets)
print("proxy coverage",[(k,sum(r[0]==k for r in targets)) for k,*_ in windows])
