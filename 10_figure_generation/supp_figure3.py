from plot_common import *
fig,a=plt.subplots(figsize=(CW,3.22),layout="constrained")
yo=np.arange(9)
q=grouped(snap("S14_template_main_F6c"),"factor")

s={(z["scenario"],z["factor"]):z for z in snap("S14_template_sensitivity_F6d")}
v=[None,"A_REMOVE_P_QC_LOCUS_VECTORS","C_EXCLUDE_SHARED_72"]
for i,f in enumerate(F):
 for j,k in enumerate(v):
  c=q[f] if k is None else s[(k,f)]
  ne=c["status"]!="EVALUABLE_SIGNED_TEMPLATE_ONLY";ok=yes(c["signed_template_support"])
  a.add_patch(Rectangle((j-.48,i-.45),.96,.90,color=("#d4eae5" if ok else "#eef0f1" if ne else "#e5e9eb"),lw=0))
  if ne: lab="NE (6)" if f=="F8" and j==2 else "NE"
  else: lab=f'{float(c["Pearson_Holm_9_conservative"]):.2g}'
  a.text(j,i,lab,ha="center",va="center",fontsize=6.0)
a.set(xlim=(-.5,2.5),ylim=(8.5,-.5),xticks=[0,1,2],xticklabels=["Primary","Exclude source P-value flags","Exclude shared clumps"],yticks=yo,yticklabels=F)
a.tick_params(length=0);a.set_title("Holm-adjusted P for signed-template correspondence")
for x in a.spines.values():x.set_visible(False)

end(fig,"Supplementary_Figure_3")
