import os
os.environ["OPENBLAS_NUM_THREADS"]="2"
os.environ["OMP_NUM_THREADS"]="2"
import csv, json, hashlib, math
from pathlib import Path
import numpy as np
from scipy.linalg import subspace_angles
from scipy.optimize import linear_sum_assignment
from scipy.stats import rankdata, t, norm

D=Path("PHASE3R2"); W=D/"work"
def read(p):
    with Path(p).open(encoding="utf-8-sig",newline="") as f: return list(csv.DictReader(f,delimiter="\t"))
def write(p,rs):
    rs=list(rs)
    assert rs,p
    with (D/p).open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for r in rs for k in r)),delimiter="\t",lineterminator="\n")
        w.writeheader();w.writerows(rs)
def arr(name):return np.loadtxt(W/f"{name}.tsv")
def unit(x):return x/np.linalg.norm(x,axis=0)
def orient(x):return x*np.where(x[np.argmax(abs(x),axis=0),np.arange(x.shape[1])]<0,-1,1)
def match(a,b):
    q=unit(a).T@unit(b);i,j=linear_sum_assignment(-abs(q))
    return q,i,j,np.where(q[i,j]<0,-1,1)
def jk(point,x,lo,hi):
    x=np.asarray(x); se=np.sqrt((len(x)-1)*np.mean((x-x.mean(0))**2,axis=0))
    return np.maximum(lo,point-1.96*se),np.minimum(hi,point+1.96*se),se
def truth(v):return v=="TRUE"
def load_traits(panel):return [r["trait_id"] for r in read(W/f"{panel}_traits.tsv")]
def structure():
    fits=read(W/"fit_qc.tsv"); assert len(fits)==2*4*2*24*2
    mats={r["tag"]:arr(r["tag"]) for r in fits if (W/(r["tag"]+".tsv")).exists()}
    f={(r["panel"],r["source"],r["PSD"],int(r["k"]),r["algorithm"]):r for r in fits}
    def fit(p,s,d,k,a):return f[p,s,d,k,a]
    def load(p,s,d,k,a):return mats.get(fit(p,s,d,k,a)["tag"])
    details=[]; summary=[]; select=[]
    for p in ("P84","P63"):
      names=load_traits(p)
      for d in ("nearPD","clip"):
       for alg in ("MINRES","PCA"):
        for k in range(2,26):
            values={}
            meta=dict(panel=p,PSD=d,k=k,algorithm=alg)
            for label,aa,bb in [("P_G",("P",k),("G",k)),("ODD_EVEN",("odd",k),("even",k))]+[
                    (f"{s}_ADJ_{j}",(s,k),(s,j)) for s in ("P","G","odd","even") for j in (k-1,k+1) if 2<=j<=25]:
                a=load(p,aa[0],d,aa[1],alg); b=load(p,bb[0],d,bb[1],alg)
                m=meta|dict(comparison=label,k_left=aa[1],k_right=bb[1],
                    proper_left=int(truth(fit(p,aa[0],d,aa[1],alg)["admissible"])),proper_right=int(truth(fit(p,bb[0],d,bb[1],alg)["admissible"])))
                if a is None or b is None:
                    summary.append(m|dict(status="FIT_UNAVAILABLE"));continue
                a=orient(a);q,i,j,sg=match(a,b); pairs={int(x):int(y) for x,y in zip(i,j)}
                score=abs(q[i,j]); angle=np.degrees(subspace_angles(a,b))[::-1]
                fraction=float(sum(score>=.85)/a.shape[1])
                med=float(np.median(score))
                values[label]=(fraction,med,m["proper_right"])
                summary.append(m|dict(status="COMPUTED",median_Tucker=med,fraction_left_Tucker_ge085=fraction,
                    median_angle=np.median(angle),max_angle=angle.max(),max_Tucker=score.max()))
                if label in ("P_G","ODD_EVEN"):
                    for x in range(a.shape[1]):
                        ca=set(np.flatnonzero(abs(a[:,x])>=.30))
                        for y in range(b.shape[1]):
                            same=pairs.get(x)==y
                            cb=set(np.flatnonzero(abs(b[:,y])>=.30)) if same else set()
                            details.append(m|dict(row_type="TUCKER",left_axis=x+1,right_axis=y+1,Tucker=q[x,y],matched=int(same),
                                core_Jaccard=len(ca&cb)/len(ca|cb) if same and ca|cb else "",
                                left_core=";".join(names[i] for i in sorted(ca)) if same else "",
                                right_core=";".join(names[i] for i in sorted(cb)) if same else ""))
                    details.extend(m|dict(row_type="ANGLE",dimension=i+1,angle_deg=z) for i,z in enumerate(angle))
            if p=="P84" and d=="nearPD" and alg=="MINRES":
                qrs=[fit(p,s,d,k,alg) for s in ("P","G","odd","even")]
                defects=[]
                if not all(truth(r["admissible"]) for r in qrs):defects.append("IMPROPER_FULL_OR_PARITY")
                rms=[float(r["RMS"]) if r["RMS"]!="NA" else np.inf for r in qrs[:2]]
                if max(rms)>.07:defects.append("RMS")
                frac,med,_=values.get("ODD_EVEN",(0,0,0))
                if frac<.60 or med<.85:defects.append("ODD_EVEN")
                subset=[names.index(x) for x in load_traits("P63")]
                z=dict(k=k,mean_RMS=np.mean(rms),odd_even_median_Tucker=med,odd_even_retained_fraction=frac,
                    proper_P=int(truth(qrs[0]["admissible"])),proper_G=int(truth(qrs[1]["admissible"])),
                    proper_odd=int(truth(qrs[2]["admissible"])),proper_even=int(truth(qrs[3]["admissible"])))
                for s in ("P","G"):
                    a=load(p,s,d,k,alg); b=load("P63",s,d,k,alg)
                    adj=max([v[0] for l,v in values.items() if l.startswith(s+"_ADJ_") and v[2]]+[0])
                    anchor=float(np.mean((abs(a)>=.30).sum(0)>=2)) if a is not None else 0
                    if a is not None and b is not None and truth(fit("P63",s,d,k,alg)["admissible"]):
                        q,i,j,_=match(a[subset],b)
                        panel_keep=float(np.mean(abs(q[i,j])>=.85))
                    else:panel_keep=0
                    for condition,reason in ((adj<.60,"ADJACENT"),(panel_keep<.60,"P63"),(anchor<.70,"ANCHORS")):
                        if condition:defects.append(s+"_"+reason)
                    z.update({s+"_adjacent":adj,s+"_P63":panel_keep,s+"_anchor":anchor})
                select.append(z|dict(eligible=int(not defects),reason=";".join(defects)))
    eligible=[r for r in select if r["eligible"]]
    chosen=min((r["k"] for r in eligible if r["mean_RMS"]<=1.10*min(q["mean_RMS"] for q in eligible)),default=None)
    for r in select:r["chosen"]=int(r["k"]==chosen)
    write("MODEL_SELECTION_GRID.tsv",select)
    write("DIMENSION_SCAN.tsv",[dict(r,row_type="FIT") for r in fits]+[dict(r,row_type="MATCH_SUMMARY") for r in summary])
    write("LOADING_AND_SUBSPACE_COMPARISON.tsv",details)
    write("figures/STRUCTURE_CURVES.tsv",summary)
    cards={}
    for alg,k in [("PCA",17)]+([("MINRES",chosen)] if chosen else []):
        a=orient(load("P84","P","nearPD",k,alg)); b=load("P84","G","nearPD",k,alg)
        q,i,j,sg=match(a,b)
        cards[alg]=(unit(a),unit(b[:,j]*sg))
    np.savez(W/"score_weights.npz",**{a+side:m for a,v in cards.items() for side,m in zip(("P","G"),v)})
    (W/"selection.json").write_text(json.dumps({"MINRES_selected":chosen,"eligible":[r["k"] for r in eligible],
        "k19":[r for r in select if r["k"]==19][0]}),encoding="utf-8")
    print("selection",chosen,"eligible",[r["k"] for r in eligible],flush=True)
    return cards,mats
if __name__=="__main__":
    structure()
