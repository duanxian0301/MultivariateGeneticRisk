from plot_common import *
from matplotlib.ticker import FixedLocator
import pandas as pd
cache=pd.read_csv(SV/"F3a_full_HM3.tsv.gz",sep="\t",float_precision="round_trip")
chrom=cache["CHR"].to_numpy(dtype=np.int16);bp=cache["BP"].to_numpy(dtype=np.int64);p=cache[[f+"_P" for f in F]].to_numpy()
assert p.shape==(1124348,9)
levels=np.arange(1,23)
lens=np.array([bp[chrom==c].max() for c in levels])
starts=np.r_[0,np.cumsum(lens[:-1],dtype=np.int64)+np.arange(1,22,dtype=np.int64)*2_500_000]
eng=bp.astype(np.int64)+starts[chrom-1]; mid=starts+lens/2
assert np.all(np.diff(mid)>0) and np.min(eng)>0 and np.max(eng)>2_500_000_000
y=-np.log10(p)
g0=-np.log10(5e-8);g9=-np.log10(5e-8/9)
fig=plt.figure(figsize=(CW,9.18),layout="constrained")
gs=fig.add_gridspec(3,1,height_ratios=[4.35,2.12,1.47])
slot=gs[0].subgridspec(3,3,wspace=.06,hspace=.08)
for k,f in enumerate(F):
 a=fig.add_subplot(slot[k//3,k%3])
 if k==0:panel(a,"a")
 for i in (0,1):
  b=chrom%2==i
  a.scatter(eng[b],y[b,k],s=.16,lw=0,c=("#427ba5" if i else "#91a9be"),rasterized=True)
 for threshold,col,ls in ((g0,T,":"),(g9,"#ad5c31","--")):a.axhline(threshold,lw=.75,c=col,ls=ls,zorder=5)
 a.set_yscale("function",functions=(lambda z:np.sqrt(np.maximum(z,0)),lambda z:z*z))
 lim=max(27,float(y[:,k].max()+3))
 a.set(ylim=(0,lim),xlim=(0,eng.max()),title=f)
 ticks=[i for i in (0,8,25,64,120,175) if i<lim]
 a.set_yticks(ticks)
 xmarks=[1,5,10,15,22]
 a.set_xticks(mid[np.array(xmarks)-1],[str(z) for z in xmarks] if k>=6 else [])
 if k%3==0:a.set_ylabel(r"$-\log_{10}(P)$")
 if k==7:a.set_xlabel("Chromosome")
 a.tick_params(length=2)
 if k==2:
  a.legend(handles=[Line2D([],[],color=T,ls=":",label=r"$5\times10^{-8}$"),
                    Line2D([],[],color="#ad5c31",ls="--",label=r"$5\times10^{-8}/9$")],loc="upper right",fontsize=5.8,handlelength=1.5,borderaxespad=.2)
m=gs[1].subgridspec(1,2,width_ratios=[2,1],wspace=.15)
a=fig.add_subplot(m[0]);panel(a,"b")
rr=grouped(snap("S5_counts_F3bc"),"factor");u=np.arange(9)
x=np.array([int(rr[f]["n_LD_clumps_P_lt_5e_8"]) for f in F]);z=np.array([int(rr[f]["n_fixed_LD_clumps_P_lt_Bonf"]) for f in F])
a.bar(u-.18,x,.36,color="#91b8d3",label="Genome-wide")
a.bar(u+.18,z,.36,color=G,label="Nine-axis corrected")
a.set(xticks=u,xticklabels=F,ylabel="Resolved factor–clump associations",ylim=(0,max(x)*1.26))
bars(a);a.legend(loc="upper right")
a=fig.add_subplot(m[1]);panel(a,"c")
counts=[int(r["n_resolved_clumps"]) for r in snap("F3c_clump_axis_multiplicity")]
a.bar(range(4),counts,.59,color=[G,T,T,T])
for j,n in enumerate(counts):a.text(j,n+8,str(n),ha="center")
a.set(xticks=range(4),xticklabels=["1","2","3","4"],xlabel="Significant axes per clump",ylabel="Unique resolved clumps",ylim=(0,397))
bars(a)
a=fig.add_subplot(gs[2]);panel(a,"d")
a.set(xlim=(0,1),ylim=(0,1)); a.axis("off")
a.text(.01,.96,"F10 associations in regions with published red-cell signals",weight="bold",va="top",fontsize=8)
for i,row in enumerate(revised("Figure_3d_F10_published_signals")):
 x=.01+i*.50
 a.add_patch(Rectangle((x,.08),.475,.70,facecolor="#f2f7fa",edgecolor="#d4e1e8",lw=.6))
 a.text(x+.04,.65,"F10 lead",color=G,weight="bold",va="center")
 a.text(x+.27,.65,"Published "+row["published_trait"]+" lead",color=P,weight="bold",va="center")
 a.text(x+.04,.47,row["F10_lead"],fontsize=8.3,va="center")
 a.text(x+.27,.47,row["published_lead"],fontsize=8.3,va="center")
 a.plot([x+.155,x+.253],[.47,.47],color="#7993a4",lw=.8)
 a.text(x+.202,.28,f'$r^2$ = {float(row["LD_r_squared"]):.3f}',ha="center",fontsize=7.2)
 a.text(x+.04,.17,"$P = "+f"{float(row['F10_P']):.2e}".split("e")[0]+r"\times10^{"+str(int(f"{float(row['F10_P']):.2e}".split("e")[1]))+"}$",fontsize=6.7)
 if row["passes_nine_axis_threshold"]=="1":
  a.text(x+.44,.17,"Passes nine-axis threshold",fontsize=6.2,ha="right",color=T)
end(fig,"Figure_3_final")
