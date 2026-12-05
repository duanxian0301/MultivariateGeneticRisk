from plot_common import *
def matrix(panel):
 q=[r for r in snap("S2_raw_matrices_F2bc") if r["panel"]==panel]
 n=int(panel[1:]);p=np.eye(n);g=p.copy()
 for r in q:
  i,j=int(r["row"])-1,int(r["column"])-1
  p[i,j]=p[j,i]=float(r["phenotypic_R"]);g[i,j]=g[j,i]=float(r["genetic_rg"])
 return p,g,float(q[0]["off_diagonal_pearson"])
CATS={"Erythrocyte":"#a7653e","Reticulocyte":"#d0a05e","Leukocyte":"#168679","Platelet":"#787caa"}
fig=plt.figure(figsize=(CW,8.91),layout="constrained")
gs=fig.add_gridspec(5,1,height_ratios=[1.50,2.75,1.35,1.44,1.05],hspace=.045)
a=fig.add_subplot(gs[0]);panel(a,"a")
a.set_title("99 blood cell traits",fontsize=7.6)
groups=snap("F2a_grouped_trait_display")
idx=np.arange(99)
for kind,c,marker in (("P84",G,"o"),("Lower precision",GRAY,"o"),("Excluded",P,"D")):
 ix=np.array([j for j,r in enumerate(groups) if r["precision_group"]==kind])
 y=axis_values([groups[j] for j in ix],"h2"); se=axis_values([groups[j] for j in ix],"h2_se")
 a.errorbar(ix,y,yerr=1.96*se,fmt=marker,ms=2.9 if kind!="Excluded" else 3.5,c=c,lw=.65,label=("84-trait primary panel" if kind=="P84" else f"{kind} ({len(ix)})"),zorder=3)
mid=[];lab=[]
for k,col in CATS.items():
 jj=idx[[r["broad_category"]==k for r in groups]]
 mid.append(np.mean(jj));lab.append(k)
 if jj[0]:a.axvline(jj[0]-.5,color="#d9e0e3",lw=.6,zorder=0)
a.set_xticks(mid,lab);a.set(xlim=(-1,99),ylabel=r"SNP heritability ($h^2$)")
a.axhline(0,ls=":",lw=.65,c=GRAY);a.tick_params(axis="x",length=0)
a.legend(ncol=3,loc="lower right",bbox_to_anchor=(1,1.015),handlelength=1,fontsize=6.6,borderaxespad=.1)
g=gs[1].subgridspec(1,2,wspace=.045)
p,G0,r=matrix("P84");a=fig.add_subplot(g[0]);b=fig.add_subplot(g[1]);panel(a,"b")
for ax,m,title,color in [(a,p,"Phenotypic correlations",P),(b,G0,"Genetic · raw LDSC",G)]:
 im=ax.imshow(m,cmap="RdBu_r",vmin=-1,vmax=1,interpolation="nearest",aspect="equal")
 ax.set_title(title,color=color,fontsize=8.2)
 ax.set_xticks([0,27,55,83],["1","28","56","84"])
 ax.set_yticks([0,27,55,83],["1","28","56","84"])
 ax.set_xlabel("Trait order")
o=np.where(abs(G0)>1);b.scatter(o[1],o[0],s=7,facecolors="none",edgecolor=INK,lw=.55)
cbar(fig,[a,b],im,"Correlation",[-1,-.5,0,.5,1],extend="both")
g=gs[2].subgridspec(1,2,wspace=.16)
for j,nam in enumerate(("P84","P63")):
 a=fig.add_subplot(g[j])
 if j==0:panel(a,"c")
 p,z,r=matrix(nam);i=np.tril_indices(len(p),-1)
 a.scatter(p[i],z[i],s=3,color=T,lw=0,alpha=.30,rasterized=True)
 low=min(-1.03,z[i].min()-.03);high=max(1.03,z[i].max()+.033)
 a.plot([-1.03,1.03],[-1.03,1.03],lw=.65,c=GRAY,ls="--",zorder=0)
 a.set(xlim=(-1.04,1.04),ylim=(low,high),xlabel="Phenotypic correlation",ylabel="Genetic correlation" if j==0 else "")
 a.text(.035,.96,f"{nam} · r = {r:.3f}",transform=a.transAxes,va="top",fontsize=7.1)
a=fig.add_subplot(gs[3]);panel(a,"d")
load=snap("S4_frozen_loadings_F2d")
r=[v for v in load if v["factor"]=="F1"]
ids=[v["trait"] for v in r]
by={(v["factor"],v["trait"]):float(v["standardized_pattern_loading"]) for v in load}
z=np.array([[by[f,t] for t in ids] for f in F]); vmax=abs(z).max()
a0=a.imshow(z,aspect="auto",cmap="RdBu_r",vmin=-vmax,vmax=vmax,interpolation="nearest")
a.set_xticks([0,20,40,60,83],["1","21","41","61","84"])
a.set_yticks(range(9),F);a.set_xlabel("Trait order shared with b")
a.set_ylim(8.5,-1.12)
for j,v0 in enumerate(r):
 a.add_patch(Rectangle((j-.5,-1.02),1,.37,facecolor=CATS[v0["category"]],edgecolor="none"))
a.legend(handles=[Patch(facecolor=c,label=k) for k,c in CATS.items()],loc="lower right",bbox_to_anchor=(1,1.006),
 ncol=4,fontsize=5.9,borderaxespad=0,handlelength=.85,columnspacing=.85)
cbar(fig,a,a0,"Standardized pattern",[-1,0,1])
a=fig.add_subplot(gs[4]);panel(a,"e")
rows=snap("S4_axis_status_F2e")
for j,key in enumerate(("stable","effect_calibrated","primary")):
 for i,row in enumerate(rows):
  y=yes(row[key]);a.scatter(i,j,s=23 if y else 14,c=T if y else "#d6dadd",marker="s",edgecolor="none")
a.axvspan(10.55,11.45,color="#fff1e8",zorder=0,lw=0)
a.set(xticks=range(17),xticklabels=FS,yticks=[0,1,2],yticklabels=["Structural stability","Calibrated SNP effects","Primary axes"],xlim=(-.5,16.5),ylim=(2.55,-.55))
a.set_title("17 genetic dimensions",fontsize=7.6)
a.tick_params(length=0)
for s in a.spines.values():s.set_visible(False)
end(fig,"Figure_2_final")
