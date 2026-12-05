from plot_common import *
fig=plt.figure(figsize=(CW,4.9),layout="constrained")
gs=fig.add_gridspec(2,2,height_ratios=[1,1.13],wspace=.15)
a=fig.add_subplot(gs[0,0]); panel(a,"a")
r=revised("Supp_Figure_1a_genetic_correlation_spectra")
for name,col in (("84",G),("98",P)):
 z=sorted(float(q["value"]) for q in r if q["panel"]==name)[:12]
 a.plot(range(1,13),z,"o-",color=col,ms=3,label=f"{name} traits")
a.axhline(0,color=GRAY,linestyle=":",lw=.65)
a.set(title="Lower tail of the raw genetic spectrum",xlabel="Eigenvalue rank from smallest",ylabel="Genetic correlation eigenvalue",xticks=[1,4,8,12])
a.legend(loc="lower right",fontsize=6.3)
bars(a)
r=revised("Supp_Figure_1bc_model_diagnostics")
models=["Archived","A","B","C"]; ym=np.arange(4)
forms=[("full_weighted","Full, weighted",G,"o"),("full_nearPD","Full, nearPD","#6c8c9e","s"),("odd","Odd chromosomes",T,"D"),("even","Even chromosomes",P,"^")]
a=fig.add_subplot(gs[0,1]);panel(a,"b")
for j,(key,lab,col,marker) in enumerate(forms):
 by={q["model"]:float(q["max_abs_residual"]) for q in r if q["dataset"]==key}
 a.scatter([by[m] for m in models],ym+(j-1.5)*.14,marker=marker,c=col,s=26,label=lab)
a.axvline(.25,color=INK,ls=":",lw=.75)
a.set(title="Maximum absolute local residual",xlabel="Absolute residual correlation",yticks=ym,yticklabels=models,ylim=(3.6,-.6),xlim=(.16,.51))
bars(a,True)
a.legend(loc="upper center",bbox_to_anchor=(.5,-.27),fontsize=6.1,ncol=2)
a=fig.add_subplot(gs[1,:]);panel(a,"c")
for i,m in enumerate(models):
 for j,(key,lab,col,_) in enumerate(forms):
  q=next(v for v in r if v["model"]==m and v["dataset"]==key)
  stage=q["local_gate"]=="TRUE"
  a.add_patch(Rectangle((j-.475,i-.44),.95,.88,color="#d3e8e4" if stage else "#e9edef",lw=0))
  reasons=q["gate_reasons"]
  t=[]
  if "residual_not_PSD" in reasons:t.append("Residual matrix not PSD")
  if "key_local_residual" in reasons:t.append("Local residual > 0.25")
  if int(q["n_negative_variances"])>0:t.append(q["n_negative_variances"]+" negative variance estimates")
  if stage:t=["Conditions met"]
  elif not t:t=["See complete diagnostic"]
  a.text(j,i,"\n".join(t),ha="center",va="center",fontsize=6.4)
a.set(title="Model suitability checks by input",xlim=(-.5,3.5),ylim=(3.56,-.58),xticks=np.arange(4),xticklabels=[q[1] for q in forms],yticks=ym,yticklabels=models)
a.tick_params(length=0)
for sp in a.spines.values():sp.set_visible(False)
end(fig,"Supplementary_Figure_1")
