from plot_common import *
fig=plt.figure(figsize=(CW,6.60),layout="constrained")
gs=fig.add_gridspec(3,1,height_ratios=[1.83,1.83,2.02],hspace=.06)
rows=snap("S8_grid_F4abd");cols=[f"ML{i}" for i in range(1,26)]
def grid(key):return axis_values(rows,key).reshape(9,25)
C=grid("S2_unsigned_cosine"); E=grid("abs_Pearson"); m=np.array([yes(r["frozen_match"]) for r in rows]).reshape(9,25)
heat_axes=[]
for k,(z,l,title,key) in enumerate([(C,"a","Unsigned composition similarity","Cosine"),(E,"b","SNP-effect correspondence across 1,124,335 jointly valid SNPs","Absolute Pearson r")]):
 a=fig.add_subplot(gs[k]);panel(a,l);heat_axes.append(a)
 im=a.imshow(z,cmap="GnBu",vmin=0,vmax=1,aspect="auto",interpolation="nearest")
 a.set_xticks(range(25),cols,rotation=0,ha="center",fontsize=6.35)
 a.set_yticks(range(9),F,fontsize=7)
 a.set_title(title)
 a.tick_params(length=0,pad=2)
 for i,j in zip(*np.where(m)):a.add_patch(Rectangle((j-.47,i-.47),.94,.94,fill=False,ec=P,lw=1))
 for sp in a.spines.values():sp.set_visible(False)
cbar(fig,heat_axes,im,"Similarity / absolute r",[0,.25,.5,.75,1])
ab=gs[2].subgridspec(1,2,width_ratios=[1.13,1],wspace=.16)
a=fig.add_subplot(ab[0]);panel(a,"c")
q=snap("S8_margin_F4c"); yy=np.arange(len(q))
for key,ci,col,marker,lab in (("frozen_abs_Pearson","frozen",T,"o","Composition-defined"),("nonmatch_abs_Pearson","nonmatch","#788991","D","Strongest other match")):
 x=axis_values(q,key);lo=axis_values(q,ci+"_CI_lo");hi=axis_values(q,ci+"_CI_hi")
 a.errorbar(x,yy,xerr=[x-lo,hi-x],fmt=marker,markersize=3.6,c=col,elinewidth=.72,capsize=1.35,label=lab,zorder=3)
a.hlines(yy,axis_values(q,"nonmatch_abs_Pearson"),axis_values(q,"frozen_abs_Pearson"),lw=.65,color="#b6c5c9",zorder=1)
a.set(yticks=yy,yticklabels=[f'{x["factor"]}  {x["frozen"]}/{x["strongest_nonmatch"]}' for x in q],xlim=(0,.82),xlabel="Absolute SNP-effect Pearson r")
a.invert_yaxis();bars(a,True);a.set_title("All nine composition-defined matches ranked first",fontsize=7)
a.legend(ncol=2,loc="upper left",bbox_to_anchor=(0,-.26),handletextpad=.25,columnspacing=.7)
a=fig.add_subplot(ab[1]);panel(a,"d")
a.scatter(C[~m],E[~m],c="#889da5",alpha=.65,s=9,lw=0,label="Other pairings (216)")
a.scatter(C[m],E[m],c=T,edgecolors="white",lw=.4,s=21,label="Composition-defined matches (9)")
a.set(xlabel="Unsigned composition cosine",ylabel="Absolute SNP-effect Pearson r",xlim=(-.025,1.035),ylim=(-.025,.80))
a.legend(loc="upper left",fontsize=6,handletextpad=.3)
vv={r["scope"]:float(r["Pearson"]) for r in snap("F4d_published_grid_correlations")}
a.text(.04,.70,f'225 pairings\nAll pairs r = {vv["ALL"]:.3f}\nNon-matched pairs r = {vv["NONMATCH_ONLY"]:.3f}',transform=a.transAxes,va="top",fontsize=6.45)

end(fig,"Figure_4_final")
