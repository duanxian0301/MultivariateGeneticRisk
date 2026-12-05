from plot_common import *
fig=plt.figure(figsize=(CW,4.85),layout="constrained")
gs=fig.add_gridspec(2,2,height_ratios=[1,1.05],hspace=.22,wspace=.17)
pairs=[("P","UKB","Phenotype–UKB",T,"o"),("P","KARJ","Phenotype–Karjalainen",P,"s"),("UKB","KARJ","UKB–Karjalainen",G,"D"),("UKB_odd","UKB_even","UKB odd–even","#768d99","^"),("KARJ_odd","KARJ_even","Karjalainen odd–even","#829b75","v")]
r={(q["resource"],q["resource_B"]):q for q in revised("Supp_Figure_4a_matrix_comparisons")}
a=fig.add_subplot(gs[0,0]);panel(a,"a")
for j,(p,k,_,c,m) in enumerate(pairs):
 q=r[(p,k)]; x=float(q["non_diagonal_Pearson"])
 lo=val(q["jk_CI_low"]);hi=val(q["jk_CI_high"])
 a.plot(x,j,marker=m,c=c,ms=5)
 if np.isfinite(lo) and np.isfinite(hi):a.hlines(j,lo,hi,color=c,lw=1)
a.set(title="Raw matrix correspondence",xlabel="Off-diagonal Pearson r",yticks=range(5),yticklabels=[x[2] for x in pairs],xlim=(.74,1.015),ylim=(4.55,-.65))
bars(a,True)
r={(q["panel"],q["resource_A"],q["resource_B"],q["k"]):q for q in revised("Supp_Figure_4bc_component_sensitivity")}
a=fig.add_subplot(gs[0,1]);panel(a,"b")
for j,(p,k,_,c,m) in enumerate(pairs):
 q=r[("NMR36",p,k,"6")]; x=float(q["Tucker_median"])
 a.scatter(x,j,c=c,marker=m,s=23)
 a.text(x+.015,j,f"{x:.3f}",va="center",fontsize=6.3)
a.set(title="Six-component loading correspondence",xlabel="Median matched Tucker congruence",yticks=range(5),yticklabels=[x[2] for x in pairs],xlim=(.55,1.06),ylim=(4.55,-.65))
bars(a,True)
a=fig.add_subplot(gs[1,:]);panel(a,"c")
for p,k,name,c,m in pairs:
 y=[float(r[("NMR36",p,k,str(d))]["Tucker_median"]) for d in (4,6,8)]
 a.plot((4,6,8),y,marker=m,color=c,label=name,lw=.95,ms=4)
for p,k,name,c,m in pairs[:2]:
 y=float(r[("NMR34",p,k,"6")]["Tucker_median"])
 a.scatter(6,y,marker=m,facecolors="white",edgecolors=c,s=38,zorder=5)
a.set(title="Sensitivity to the number of retained components",xlabel="Number of components",ylabel="Median matched Tucker congruence",xticks=[4,6,8],xlim=(3.6,8.4),ylim=(.55,1.015))
bars(a)
a.legend(ncol=3,bbox_to_anchor=(.5,-.23),loc="upper center",fontsize=6.1)
end(fig,"Supplementary_Figure_4")
