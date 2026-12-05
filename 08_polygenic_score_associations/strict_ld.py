from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor,as_completed
import json,math,time
from pathlib import Path
from pan_ld import pairs,read,write,needed,execute,STORE,D
m=defaultdict(list);m80=defaultdict(list)
for r in read("AUDIT/C4_MASKS.tsv"):
    if r["definition"]=="prefix90":m[r["axis"],r["trait"],r["score"]].append(r["SNP"])
    if r["definition"]=="prefix80":m80[r["axis"],r["trait"],r["score"]].append(r["SNP"])
def required(a,t,tags):
    if not all(m[a,t,g] for g in tags):return {}
    c=defaultdict(set)
    for b,r,s,_,_ in needed({s for g in tags for s in m[a,t,g]}):c[b].add((r,s))
    return c
def cost(spec):
    return sum((max(i for i,j in x)+1)*32768 for x in spec.values()) 
def choose():
    roster=[]
    for name,tags in [("BA",("B_genetic","A_published")),("CD",("C_shared","D_additional"))]:
        pool={}
        for a,t in pairs:
            c=required(a,t,tags)
            key=tuple((b,tuple(sorted(rs))) for b,rs in sorted(c.items()))
            if c and key not in pool:pool[key]=(cost(c),a,t,c)
        best=sorted(pool.values(),key=lambda x:(x[0],x[1],x[2]))[:2]
        roster.extend((name,*r) for r in best)
    q=defaultdict(set)
    for nm,num,a,t,req in roster:
        for b,v in req.items():q[b]|=v
    write("AUDIT/STRICT_PAN90_SELECTION.tsv",[dict(contrast=nm,axis=a,trait=t,uncompressed_prefix_cost=num,blocks=len(req),
        choice="Two least-cost nonduplicate marker unions per required contrast, no outcome association input") for nm,num,a,t,req in roster])
    print("strict eligible selected",len(q),flush=True)
    # Work on a tile after the primary writer has committed it. Independent tiles
    # can start immediately and retain a shared checkpoint.
    primary=defaultdict(set)
    for a,t in pairs:
        ids={s for (aa,tt,g),ss in m80.items() if (a,t)==(aa,tt) for s in ss}
        for b,r,j,_,_ in needed(ids):primary[b].add((r,j))
    pending={b:rs for b,rs in q.items() if b in STORE}
    results=[]
    with ThreadPoolExecutor(8) as pool:
        while pending:
            status=Path("AUDIT/LD_FETCH_prefix80.tsv").is_file()
            ready=[b for b in pending if status or b not in primary or (D/"ld_entries"/f"{b}.json").is_file()]
            if not ready:
                time.sleep(10)
                continue
            fs=[pool.submit(execute,(b,pending.pop(b))) for b in ready]
            for f in as_completed(fs):
                results.append(f.result())
                if len(results)%10==0:print(len(results),sum(r["status"]=="OK" for r in results),flush=True)
            write("AUDIT/LD_FETCH_strict_pan90_partial.tsv",results)
    write("AUDIT/LD_FETCH_strict_pan90.tsv",results)
if __name__=="__main__":choose()
