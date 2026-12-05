from collections import defaultdict
import os,sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from rescue_inputs import read,write,pairs
root=Path("..").resolve()
sys.path.insert(0,str(root/"PHASE3P_R/scripts"))
os.chdir(root)
import query_ranges as q
D=root/"C4_C5_RESCUE_RELAXED_GATE"
def run():
    candidates=list(read(D/"AUDIT/FROZEN_CANDIDATES.tsv"))
    goals=defaultdict(dict)
    from rescue_inputs import match
    for axis,trait in pairs:
        for r in candidates:
            want={(axis,"B_genetic"),(axis,"C_shared"),(axis,"D_additional"),(match[axis],"A_published"),(trait,"E_single")}
            if (r["score"],r["group"]) in want:goals[trait][r["SNP"]]=r
    m=q.manifests(); outcomes=[]
    for t in goals:
        cached={r["SNP"]:r for r in read(root/"PHASE3P_R/work/queries"/f"locus_{t}.tsv")}
        outcomes.extend(cached[s] for s in goals[t] if s in cached and cached[s]["status"]=="OK" and cached[s]["P_check"]=="1")
        goals[t]={s:r for s,r in goals[t].items() if s not in cached or cached[s]["status"]!="OK" or cached[s]["P_check"]!="1"}
    print("cached",len(outcomes),"targets",sum(len(v) for v in goals.values()),flush=True)
    with ThreadPoolExecutor(10) as p:meta={x["trait"]:x for x in p.map(q.init,[(t,m[t]) for t in goals])}
    jobs=[(t,meta[t],a,b,k) for t,v in goals.items() for a,b,k in q.build(meta[t],v.values())]
    found=defaultdict(set);fails={}; print("requests",len(jobs),flush=True)
    with ThreadPoolExecutor(24) as p:
        for t,points,rr,nb,error in p.map(q.region,jobs):
            for s,v in rr.items():found[t,s].update(v)
            if error:
                for _,_,s in points:fails[t,s]=error
    for t,v in goals.items():
        for s,r in v.items():outcomes.append(q.extract(meta[t],r,found[t,s],fails.get((t,s),"")))
    write(D/"AUDIT/PAN_TARGET_OUTCOMES.tsv",outcomes)
if __name__=="__main__":run()
