from base import *

z=np.load(W/"score_weights.npz")
P,G=z["PCAP"],z["PCAG"]
S=arr("S84");H=np.sqrt(np.diag(S))[:,None]
def score_rg(a,b,s):
    x=np.sum(a*(s@a),axis=0);y=np.sum(b*(s@b),axis=0)
    assert min(x)>0 and min(y)>0
    return (a.T@s@b)/np.sqrt(x[:,None]*y[None,:])

d=arr("delete_S84");assert d.shape==(200,3570)
ii,jj=np.triu_indices(84)
sdel=np.zeros((200,84,84));sdel[:,ii,jj]=d;sdel[:,jj,ii]=d
assert np.max(abs((sdel.mean(0)-S)))<.02
out=[]
for lab,a,b in (("COMMON_IRNT_L2",P,G),("BOTH_GENETIC_SD",unit(P/H),unit(G/H))):
    r=score_rg(a,b,S)
    all_r=np.array([score_rg(a,b,s) for s in sdel])
    lo,hi,se=jk(r,all_r,-1,1)
    for i in range(17):
        for j in range(17):
            out.append(dict(scope="FULL_S_CONDITIONAL",algorithm="PCA",scale=lab,axis_P=i+1,axis_G=j+1,matched=int(i==j),
               rg=r[i,j],CI_lo=lo[i,j],CI_hi=hi[i,j],block_SE=se[i,j],n_blocks=200,S_nonPSD_out_of_bounds=int(abs(r[i,j])>1),
               LDSC="NOT_EVALUABLE",estimator="FIXED_WEIGHT_S_MOMENT_NOT_INDEPENDENT"))
for train,test in (("odd","even"),("even","odd")):
    k=17
    b=arr(f"P84_{train}_nearPD_{k}_PCA")
    q,i,j,sg=match(P,b);b=unit(b[:,j]*sg)
    for lab,a,v in (("COMMON_IRNT_L2",P,b),("BOTH_DIVIDE_TRAIN_GENETIC_SD",unit(P/np.sqrt(np.diag(arr(f"S84_{train}")))[:,None]),
             unit(b/np.sqrt(np.diag(arr(f"S84_{train}")))[:,None]))):
        rv=score_rg(a,v,arr(f"S84_{test}")).diagonal()
        learning=abs(q[i,j])
        for qaxis,rg in enumerate(rv,1):
            out.append(dict(scope=f"TRAIN_{train.upper()}_TEST_{test.upper()}",algorithm="PCA",scale=lab,axis_P=qaxis,axis_G=qaxis,matched=1,
                rg=rg,S_nonPSD_out_of_bounds=int(abs(rg)>1),train_Tucker=learning[qaxis-1],LDSC="NOT_EVALUABLE",
                estimator="CHROMOSOME_HELDOUT_S_MOMENT_S4_SHARED_NO_INDEPENDENT_COHORT",n_blocks=0))
write("GENETIC_CORRELATION_COMPARISON.tsv",out)
write("figures/FIXED_SCORE_RG.tsv",[r for r in out if r["matched"]])
old=Path("PHASE3R/work")
a=orient(np.loadtxt(old/"P84_P_nearPD_17_PCA.tsv"))
b=np.loadtxt(old/"P84_G_nearPD_17_PCA.tsv")
q,i,j,sg=match(a,b)
assert np.max(abs(P-unit(a)))<1e-13 and np.max(abs(G-unit(b[:,j]*sg)))<1e-13
ext=read("PHASE3R/EXTERNAL_TEMPLATE_COMPARISON.tsv")
assert len(ext)==613
write("EXTERNAL_COMPARISON.tsv",[dict(r,algorithm="PCA17",provenance="EXACT_WEIGHT_MATCH_PHASE3R_REUSED",
    interpretation="SAME_VARIANT_SAME_25_TRAITS_SIGNED_TEMPLATE_CONDITIONAL_ON_SELECTION") for r in ext])
print("rg",[(q,float(np.median([r["rg"] for r in out if r["scope"]==q and r["matched"] and r["scale"]=="COMMON_IRNT_L2"]))) for q in sorted({r["scope"] for r in out})],flush=True)
