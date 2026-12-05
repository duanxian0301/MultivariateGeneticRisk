from plot_common import *

fig=plt.figure(figsize=(CW,6.45),layout="constrained")
gs=fig.add_gridspec(2,2,height_ratios=[1,1],width_ratios=[1.17,1],hspace=.17,wspace=.12)

ax=fig.add_subplot(gs[0,0]); panel(ax,"a")
rows=revised("Figure_5a_bidirectional_recovery")
for j,r in enumerate(rows):
 link,other=int(r["linked"]),int(r["other"])
 ax.barh(j,link,.45,color=T)
 ax.barh(j,other,.45,left=link,color=P if j==0 else G)
 ax.text(link*.52,j,str(link),ha="center",va="center",color="white",weight="bold")
 if other>30:
  ax.text(link+other*.5,j,str(other),ha="center",va="center",color="white",weight="bold")
 else:
  ax.annotate(str(other),(link+other*.5,j+.2),xytext=(0,-13),textcoords="offset points",ha="center",fontsize=6.4,
              arrowprops=dict(arrowstyle="-",lw=.55,color=P))
 ax.text(link+other+9,j,r["total"],ha="left",va="center",weight="bold")
ax.set(title="Phenotypic recovery: 172/187 (92.0%)",xlabel="Resolved factor–LD clump associations",yticks=[0,1],yticklabels=["Phenotypic","Genetic"],xlim=(0,545),ylim=(1.58,-.65),xticks=[0,100,200,300,400,500])
ax.legend(handles=[Patch(fc=T,label="Linked"),Patch(fc=P,label="Phenotypic, unlinked"),Patch(fc=G,label="Genetic, additional")],loc="upper center",bbox_to_anchor=(.50,-.21),ncol=2,fontsize=6.1,handlelength=1)
bars(ax,True)

ax=fig.add_subplot(gs[0,1]);panel(ax,"b")
rows=grouped(revised("Figure_5b_by_axis"),"factor"); yy=np.arange(len(F))
shared=np.array([int(rows[f]["shared"]) for f in F])
additional=np.array([int(rows[f]["additional"]) for f in F])
ax.barh(yy,shared,.63,color=T,label="Shared")
ax.barh(yy,additional,.63,left=shared,color=G,label="Additional")
ax.set(title="Genetic-side evidence by axis",xlim=(0,151),xlabel="Factor–LD clump associations",yticks=yy,yticklabels=F,ylim=(8.55,-.55))
ax.legend(loc="lower right",fontsize=6.2)
bars(ax,True)

ax=fig.add_subplot(gs[1,0]);panel(ax,"c")
r=revised("Figure_5c_evidence_counts")
lab=["Published correspondence","Same-direction Pan-UKB GWS","Descriptive multitrait evidence","Retained in both error scenarios","Strict threshold, redefined¹"]
v=axis_values(r,"count"); y=np.array([0,1,2,3,4.55])
ax.barh(y,v,.57,color=[T,T,T,"#6c818c",G])
for i,n in enumerate(v):ax.text(n+5,y[i],str(int(n)),va="center",fontsize=7,weight="bold")
ax.axhline(3.76,c="#bdc7ca",lw=.65,ls=":")
ax.axvline(312,ymin=.30,c="#aabbbe",lw=.7,ls=":")
ax.set(title="Evidence among 312 additional associations",xlim=(0,351),ylim=(5.1,-.58),xlabel="Factor–LD clump associations",yticks=y,yticklabels=lab,xticks=[0,100,200,300])
ax.tick_params(axis="y",labelsize=6.25)
bars(ax,True)

ax=fig.add_subplot(gs[1,1]);panel(ax,"d")
r=revised("Figure_5d_direction_and_significance_bins"); y=np.arange(len(r))
labels=["Same direction\nP < 0.001","Same direction\n0.001 ≤ P < 0.01","Same direction\n0.01 ≤ P < 0.05","Same direction\nP ≥ 0.05","Opposite direction"]
n=axis_values(r,"count")
ax.barh(y,n,.58,color=[T,"#63a39a","#94c2ba","#c9dadb","#99a7ad"])
for i,k in enumerate(n):ax.text(k+4,y[i],str(int(k)),va="center",weight="bold",fontsize=6.9)
ax.set(title="Matched phenotypic effects",xlabel="Additional factor–LD clump associations",xlim=(0,277),yticks=y,yticklabels=labels,ylim=(4.6,-.65))
ax.tick_params(axis="y",labelsize=6.35)
bars(ax,True)
end(fig,"Figure_5_final")
