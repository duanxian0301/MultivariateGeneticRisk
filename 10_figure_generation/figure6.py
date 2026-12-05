from plot_common import *

fig=plt.figure(figsize=(CW,7.2),layout="constrained")
gs=fig.add_gridspec(2,1,height_ratios=[1,1.04],hspace=.18)
top=gs[0].subgridspec(1,2,width_ratios=[1.37,1],wspace=.16)
a=fig.add_subplot(top[0]);panel(a,"a")
r={(q["factor"],int(q["core_rank"])):q for q in revised("Figure_6a_trait_coverage")}
for i,f in enumerate(F):
 for j in range(5):
  row=r[(f,j+1)];name=row["trait"]
  a.add_patch(Rectangle((j-.47,i-.43),.94,.86,lw=0,facecolor="#d2e9e4" if row["Pan_UKB_measured"]=="1" else "#edf0f1"))
  a.text(j,i,name,ha="center",va="center",fontsize=5.45 if len(name)>10 else 6.3)
a.set(title="Pan-UKB coverage of core traits",xlabel="Rank among the five core traits",xlim=(-.53,4.53),ylim=(8.58,-.55),xticks=range(5),xticklabels=range(1,6),yticks=range(9),yticklabels=F)
a.legend(handles=[Patch(fc="#d2e9e4",label="Measured"),Patch(fc="#edf0f1",label="Not matched")],loc="lower left",bbox_to_anchor=(0,-.30),ncol=2,fontsize=6.5)
a.tick_params(length=0)
for sp in a.spines.values():sp.set_visible(False)

right=top[1].subgridspec(2,1,height_ratios=[1,1],hspace=.28)
a=fig.add_subplot(right[0]);panel(a,"b")
r=revised("Figure_6b_Pan_UKB_support")[:2]
n=axis_values(r,"supported");yy=np.arange(2)
a.barh(yy,[410]*2,.43,color="#edf1f2")
a.barh(yy,n,.43,color=[T,"#77afa8"])
for j,v in enumerate(n):a.text(v-9,j,f"{int(v)}/410",ha="right",va="center",color=("white" if j==0 else "#102c30"),weight="bold")
a.set(title="Pan-UKB support across distinct clumps",xlim=(0,425),yticks=yy,yticklabels=["Genome-wide","External Bonferroni"],ylim=(1.58,-.55),xticks=[])
for sp in a.spines.values():sp.set_visible(False)
a.tick_params(length=0)

a=fig.add_subplot(right[1]);panel(a,"c")
r=revised("Figure_6c_support_summary")
for j,row in enumerate(r):
 a.barh(j,156,.43,color="#edf1f2")
 a.barh(j,150,.43,color=T)
 a.text(147,j,"150/156",ha="right",va="center",color="white",weight="bold")
a.set(title="Matched Pan-UKB GWS support",xlim=(0,163),ylim=(1.58,-.55),xticks=[],yticks=yy,yticklabels=["Additional","Shared"])
for sp in a.spines.values():sp.set_visible(False)
a.tick_params(length=0)

bottom=gs[1].subgridspec(1,2,width_ratios=[1.05,1.1],wspace=.25)
a=fig.add_subplot(bottom[0]);panel(a,"d")
r=grouped(revised("Figure_6d_signed_templates"),"factor")
for i,f in enumerate(F):
 q=r[f]
 if q["evaluability"]=="Not evaluable":
  a.text(.99,i,"NE",fontsize=6.2,ha="right",va="center")
  continue
 a.hlines(i,float(q["null_P025"]),float(q["null_P975"]),lw=1.2,color="#abb8bd")
 a.plot(float(q["null_mean_r"]),i,"|",c="#829098",ms=4)
 a.scatter(float(q["observed_r"]),i,s=19,c=T,zorder=4)
 a.text(.99,i,f'{float(q["Holm_P"]):.2g}',fontsize=6.2,ha="right",va="center")
a.axvline(0,ls=":",lw=.65,c=GRAY)
a.set(title="Signed-template comparison",xlim=(-.46,1.04),ylim=(8.56,-.60),yticks=range(9),yticklabels=F,xlabel="Signed-template Pearson r",xticks=[-.4,0,.4,.8])
a.text(.99,1.01,"Holm P",transform=a.transAxes,ha="right",fontsize=6.3)
a.legend(handles=[Line2D([],[],marker="o",ls="",color=T,label="Observed"),Line2D([],[],color="#abb8bd",label="Null central 95%")],
 loc="lower left",bbox_to_anchor=(0,-.32),fontsize=6.25,handlelength=1.2,ncol=2,columnspacing=.8)
a=fig.add_subplot(bottom[1]);panel(a,"e")
data=revised("Figure_6e_selected_candidates"); keys=list(dict.fromkeys(q["SNP"] for q in data))
markers=["o","s","D","^","v","P","X",">"]
for j,k in enumerate(keys):
 q=[r for r in data if r["SNP"]==k]
 x=[float(z["Pan_UKB_beta"])/float(z["Pan_UKB_SE"]) for z in q]
 y=[float(z["MVP_beta"])/float(z["MVP_SE"]) for z in q]
 a.scatter(x,y,c=(T if j%2==0 else G),marker=markers[j],s=25,edgecolor="white",linewidth=.4,label=k)
a.axvline(0,lw=.65,c=GRAY,zorder=0)
a.axhline(0,lw=.65,c=GRAY,zorder=0)
a.set(title="Eight preselected candidate signals",xlabel="Pan-UKB aligned SNP–trait Z",ylabel="MVP aligned SNP–trait Z")
a.legend(loc="upper left",bbox_to_anchor=(0,-.20),ncol=2,columnspacing=.85,fontsize=6.1,handletextpad=.4)
end(fig,"Figure_6_final")
