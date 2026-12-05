from bisect import bisect_right
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import gzip,json,sys,time
from pathlib import Path
from rescue_inputs import read,write,PRE
sys.path.insert(0,str((PRE/"AUDIT").resolve()))
from official_ld_slice import base,fetch,row_records
def run():
    meta=json.loads(gzip.decompress((PRE/"LOCAL_CACHE/rows").read_bytes())); raw=meta["_partFiles"]; bounds=meta["_jRangeBounds"]
    def pos(i,j):
        r=bounds[i][j]["locus"]; c=r["contig"]; return (int(c) if c.isdecimal() else 100,r["position"])
    lo=[pos(i,"start") for i in range(len(raw))]
    want={r["SNP"]:r for r in read("AUDIT/FROZEN_CANDIDATES.tsv")}
    todo=defaultdict(dict)
    for s,r in want.items():
        cp=(int(r["CHR"]),int(r["BP"]))
        j=bisect_right(lo,cp)-1
        for k in range(max(0,j-1),min(len(raw),j+2)):
            if lo[k]<=cp<=pos(k,"end"):todo[k][s]=r
    def attempt(i):
        for t in range(3):
            try:return list(row_records(fetch(base+"variant.ht/rows/parts/"+raw[i],200000)))
            except Exception as error:time.sleep(.4*(t+1))
        return []
    found=defaultdict(list)
    with ThreadPoolExecutor(23) as p:
        for i, rr in zip(todo,p.map(attempt,todo)):
            for c,bp,ab,s,af,j in rr:
                r=todo[i].get(s)
                if r and c==r["CHR"] and bp==int(r["BP"]) and set(ab)=={r["A1"],r["A2"]}:
                    found[s].append(dict(SNP=s,CHR=c,BP=bp,REF=ab[0],ALT=ab[1],AF=af,index=j))
    write("AUDIT/OFFICIAL_INDEX.tsv",[v[0] for v in found.values() if len(v)==1])
    print(len(want),len(todo),len(found),flush=True)
if __name__=="__main__":run()
