import io
from collections import Counter, defaultdict
from pathlib import Path
import os
import csv, math
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.ticker import MaxNLocator
from PIL import Image

OUT=Path(os.environ.get("INTERVAL_FIGURE_OUTPUT", "generated_figures"))
OUT.mkdir(parents=True, exist_ok=True)
(OUT / "SOURCE_DATA").mkdir(exist_ok=True)
ROOT=Path(os.environ.get("INTERVAL_ARTIFACT_ROOT", "data"))/"Plotting_inputs"
AUDIT=ROOT/"External_score_and_disease"
RESCUE=ROOT/"Score_coverage"
P="#c26a3b"; G="#286192"; T="#17786f"; GRAY="#a8aeb3"; INK="#24333e"
LIGHT="#edf0f1"; MID="#556771"; FADE="#e3e8ea"
mpl.rcParams.update({"font.family":"sans-serif","font.sans-serif":["Arial","Helvetica","DejaVu Sans"],"font.size":6.5,
    "pdf.fonttype":42,"pdf.compression":8,"savefig.facecolor":"white","axes.spines.right":False,"axes.spines.top":False,
    "axes.linewidth":.60,"axes.labelcolor":INK,"text.color":INK,"xtick.color":INK,"ytick.color":INK,
    "legend.frameon":False,"legend.fontsize":6,"xtick.labelsize":6,"ytick.labelsize":6,
    "xtick.major.width":.55,"xtick.major.size":2.5,"xtick.major.pad":2})
def read(p):
    with p.open(encoding="utf-8-sig",newline="") as f: return list(csv.DictReader(f,delimiter="\t"))
def save_tsv(p,data):
    columns=list(dict.fromkeys(k for row in data for k in row))
    with p.open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,columns,delimiter="\t",lineterminator="\n",restval="NA")
        w.writeheader();w.writerows(data)
effect_rows=read(AUDIT/"01_C4_COMPLETE_EFFECT_SIZES.tsv")
robustness=read(AUDIT/"03_C4_ROBUSTNESS_AND_FAIRNESS.tsv")
locations=[r for r in read(AUDIT/"04_C5_DISEASE_LOCUS_INTERPRETATION.tsv") if r["representative_by_prior_rule"]=="1"]
effects={(r["axis"],r["trait"],r["score_or_comparison"],r["definition"],r["reference"]):r for r in effect_rows}
fair={(r["axis"],r["trait"],r["contrast"],r["design"]):r for r in robustness}
coverage={(r["axis"],r["trait"],r["score"].split("_")[0],r["definition"]):r for r in read(RESCUE/"C4_COVERAGE.tsv")}
order=list(dict.fromkeys((r["axis"],r["trait"]) for r in effect_rows if r["definition"]=="prefix80" and r["reference"]=="Pan_EUR"))
mapping={"B_minus_A":"B_vs_A","CD_minus_C":"C_plus_D_vs_C","D_given_C":"D_given_C"}
stable={(r["axis"],r["trait"],r["contrast"]) for r in read(AUDIT/"AUDIT/C4_UPSTREAM_STABLE_ROWS.tsv")}
display_traits={"NEUTn":"NEUT#", "EOn":"EO#", "EOpct":"EO%", "HLSRn":"HLSR#", "HLSRpct":"HLSR%", "RBCn":"RBC#"}
def label(k): return k[0]+" · "+display_traits.get(k[1],k[1])
def num(r,k="association_index"):
    try:
        return float(r.get(k,"NE"))
    except (ValueError,TypeError):
        return np.nan
def at(k,mode,d="prefix80",ref="Pan_EUR"): return effects.get((*k,mode,d,ref),{})
def flag(k,mode):return int((*k,mapping.get(mode,mode)) in stable)
def is_ne(r):return not np.isfinite(num(r))
assert len(order)==13 and len(stable)==13 and len(locations)==19
assert len({r["clump"] for r in locations})==17
assert sum(r["distinct_clump_all25_covered_in_representative"]=="0" for r in locations)==15
main=[]; supp=[]
def log(data,panel,row,**extra): data.append(dict(row,panel=panel,**extra))
def make(height):return plt.figure(figsize=(180/25.4,height/25.4),facecolor="white")
def axes(f,h,x,top,w,ah):
    return f.add_axes([x/180,1-(top+ah)/h,w/180,ah/h])
def head(f,h,x,y,l,title):
    f.text(x/180,1-y/h,l,fontsize=8,fontweight="bold",va="center")
    f.text((x+5)/180,1-y/h,title,fontsize=7,fontweight="bold",va="center")
def key(color,marker,label,filled=True):
    return Line2D([],[],marker=marker,linestyle="none",markeredgecolor=color,markerfacecolor=color if filled else "white",
                  markeredgewidth=.7,markersize=3.7,label=label)
def marker(ax,row,y,c,shape,fill=True,ne=False):
    x,lo,hi=(num(row,k) for k in ("association_index","index_CI_low","index_CI_high"))
    if not np.isfinite(x):
        if ne:ax.text(1.015,y,"NE",transform=ax.get_yaxis_transform(),fontsize=5.25,color=MID,va="center")
        return
    assert lo<=x<=hi
    ax.plot([lo,hi],[y,y],color=c,lw=.65,zorder=2,solid_capstyle="round")
    ax.plot(x,y,marker=shape,linestyle="none",ms=3.3,mec=c,mew=.65,mfc=c if fill else "white",zorder=3)
def ranges(ax,rr,step=None):
    lows=[num(r,"index_CI_low") for r in rr if not is_ne(r)]
    highs=[num(r,"index_CI_high") for r in rr if not is_ne(r)]
    if not lows:return
    lo=min(0,min(lows));hi=max(0,max(highs));delta=hi-lo
    ax.set_xlim(lo-delta*.06,hi+delta*.065)
    ax.xaxis.set_major_locator(MaxNLocator(nbins=4,steps=[1,2,2.5,5,10]))
    if step is not None:ax.set_xticks(step)
def rows(ax,labels,extent=0.54):
    ax.set_ylim(len(labels)-1+extent,-extent);ax.set_yticks(range(len(labels)),labels)
    ax.tick_params(axis="y",length=0,pad=3);ax.spines["left"].set_visible(False)
    ax.axvline(0,color=GRAY,lw=.55,zorder=0)
def legend(f,h,x,y,items,ncol=None):
    f.legend(handles=items,loc="center left",bbox_to_anchor=(x/180,1-y/h),
        ncol=ncol or len(items),handletextpad=.26,handlelength=1.0,columnspacing=.85,borderaxespad=0,fontsize=6)
def out(f,n):
    f.canvas.draw()
    d=f.canvas.get_renderer()
    bounds=[]
    for t in f.findobj(mpl.text.Text):
        if t.get_visible() and t.get_text() and t.get_alpha()!=0:
            box=t.get_window_extent(renderer=d)
            if min(box.x0,box.y0)<-1 or box.x1>f.bbox.width+1 or box.y1>f.bbox.height+1:
                if t.get_clip_on():continue
                bounds.append(t.get_text())
    if bounds:raise ValueError(f"Out of canvas text for {n}: {bounds}")
    for ex, dpi in (("png", 300), ("pdf", 600), ("tiff", 600)):
        path = OUT / f"{n}.{ex}"
        if ex == "pdf":
            f.savefig(path, dpi=dpi)
            continue
        raster = io.BytesIO()
        f.savefig(raster, dpi=dpi, format="png")
        raster.seek(0)
        with Image.open(raster) as image:
            image.convert("RGB").save(path, dpi=(dpi, dpi))
    plt.close(f)
def for_design(k,m,name):
    if name=="Natural score (EUR)":
        return at(k,m,"available","EUR489")
    if name=="80% · Pan":
        return at(k,m)
    if name=="90% · Pan":
        return at(k,m,"prefix90","Pan_EUR")
    if name=="80% · EUR":
        return at(k,m,"prefix80","EUR489")
    if name=="90% · EUR":
        return at(k,m,"prefix90","EUR489")
    signed={"Common SNPs":"common_SNPs","Equal SNP count":"equal_SNP_count","Top weight removed":"delete_largest_weight"}
    key=signed[name]
    if key=="equal_SNP_count" and m!="B_minus_A":
        key={"CD_minus_C":"equal_SNP_count_fixed_combo","D_given_C":"equal_SNP_count_conditional"}[m]
    return fair.get((*k,m,key),{})
DESIGNS=["80% · Pan","Natural score (EUR)","Common SNPs","Equal SNP count","Top weight removed","90% · Pan","80% · EUR"]
TRAITS=[label(k) for k in order]

def figure7():
    h=169;f=make(h)
    head(f,h,4,4,"a","Matched scores and target-trait baseline")
    head(f,h,91,4,"b","Contribution of additional signals")
    ax=axes(f,h,24,14,56,49); bx=axes(f,h,111,14,61,49)
    legend(f,h,8,9,[key(P,"o","A · Published factor"),key(G,"s","B · Genetic factor"),key(MID,"^","E · Single trait")])
    legend(f,h,95,9,[key(G,"o","C+D − C"),key(T,"s","D | C"),key(INK,"D","Sensitivity-supported")])
    rows(ax,TRAITS);rows(bx,TRAITS)
    aa=[];bb=[]
    for y,k in enumerate(order):
        for m,cc,s,dy in (("A",P,"o",-.23),("B",G,"s",0),("E",MID,"^",.23)):
            r=at(k,m);marker(ax,r,y+dy,cc,s,ne=True);aa.append(r);log(main,"7a",r)
        pair_ne=all(is_ne(at(k,m)) for m in ("CD_minus_C","D_given_C"))
        if pair_ne:bx.text(1.015,y,"NE",transform=bx.get_yaxis_transform(),fontsize=5.25,color=MID,va="center")
        for m,cc,s,dy in (("CD_minus_C",G,"o",-.18),("D_given_C",T,"s",.18)):
            r=at(k,m);require=flag(k,m);marker(bx,r,y+dy,cc,"D" if require else s,ne=not pair_ne);bb.append(r)
            log(main,"7b",r,sensitivity_supported=require)
    ranges(ax,aa);ranges(bx,bb)
    ax.set_xlabel("Summary-association index",labelpad=2)
    bx.set_xlabel("Difference or conditional index",labelpad=2)
    head(f,h,4,76,"c","F8 · haemoglobin association")
    cx=axes(f,h,16,82,62,27)
    hgb=("F8","HGB")
    for i,(lo,hi,delta) in enumerate((("A","B","B_minus_A"),("C","CD","CD_minus_C"))):
        r0=at(hgb,lo); r1=at(hgb,hi); d=at(hgb,delta)
        rel=num(d,"relative_index_difference_if_positive_base")
        assert abs(rel-(num(r1)-num(r0))/num(r0))<1e-10
        cx.plot([num(r0),num(r1)],[i,i],lw=.95,color=GRAY,zorder=1)
        marker(cx,r0,i,P if lo=="A" else MID,"o")
        marker(cx,r1,i,G if hi=="B" else T,"s")
        cx.annotate(f"+{rel:.1%}",(num(r1),i),xytext=(7,0),textcoords="offset points",va="center",fontsize=7)
        for r in (r0,r1,d):log(main,"7c",r)
    rows(cx,["A → B","C → C+D"],.63)
    cx.set_xlim(.065,.144);cx.set_xticks([.07,.09,.11,.13]);cx.set_xlabel("Summary-association index",labelpad=2)
    head(f,h,91,76,"d","Sensitivity of the B−A contrast")
    dx=axes(f,h,124,82,48,29)
    legend(f,h,119,79,[key(G,"o","F8 · HGB"),key(T,"s","F4 · EO%")])
    rows(dx,DESIGNS);dr=[]
    for y,name in enumerate(DESIGNS):
        for (k,c,s,oy) in ((hgb,G,"o",-.17),(("F4","EOpct"),T,"s",.17)):
            r=for_design(k,"B_minus_A",name)
            marker(dx,r,y+oy,c,s,ne=True)
            dr.append(r);log(main,"7d",r,display_design=name)
    ranges(dx,dr)
    dx.set_xlabel("Difference in summary-association index",labelpad=2)
    head(f,h,4,122,"e","Disease associations at additional factor leads")
    f.text(13/180,1-127/h,"19 corrected disease–clump associations across 17 distinct clumps",fontsize=6.5,va="center")
    legend(f,h,106,127,[key(T,"o","Outside 25-factor coverage (15)"),key(MID,"s","Covered (4)")])
    ex=axes(f,h,38,132,133,28)
    endpoint={"D3_ANAEMIA_IRONDEF":"Iron-deficiency anaemia","POLYCYTVERA":"Polycythaemia vera","Neale VTE":"VTE (Neale sensitivity)",
              "J10_ASTHMA_EXMORE":"Asthma","K11_IBD_STRICT":"IBD","M13_RHEUMA":"Rheumatoid arthritis"}
    groups=defaultdict(list)
    for r in locations:groups[r["endpoint"]].append(r)
    highlights={"rs2736100":"TERT","rs558240":"ABO","rs2155219":"11q13.5"}
    for y,ep in enumerate(endpoint):
        g=sorted(groups[ep],key=lambda r:float(r["Bonferroni_493x6"]),reverse=True)
        for j,r in enumerate(g):
            v=-math.log10(float(r["Bonferroni_493x6"]))
            outside=r["distinct_clump_all25_covered_in_representative"]=="0"
            yp=y+(.62*(j/(len(g)-1)-.5) if len(g)>1 else 0)
            ex.plot(v,yp,marker="o" if outside else "s",ms=3.55,color=T if outside else MID,linestyle="none")
            if r["lead"] in highlights:
                oj=(6,7) if r["lead"]=="rs2155219" and ep=="J10_ASTHMA_EXMORE" else (5,0)
                ex.annotate(highlights[r["lead"]],(v,yp),xytext=oj,textcoords="offset points",va="center",fontsize=5.8,
                    arrowprops={"arrowstyle":"-","linewidth":.45,"color":MID,"shrinkA":1,"shrinkB":2} if oj[1] else None)
            log(main,"7e",r,display_neglog10_Bonferroni=v)
    ex.set_ylim(5.48,-.48);ex.set_yticks(range(len(endpoint)),list(endpoint.values()))
    ex.spines["left"].set_visible(False);ex.tick_params(axis="y",length=0,pad=3)
    ex.axvline(-math.log10(.05),color=GRAY,lw=.55,ls="--")
    ex.set_xlim(1,25.4);ex.set_xticks([5,10,15,20,25]);ex.set_xlabel(r"$-\log_{10}$(Bonferroni-adjusted P)",labelpad=2)
    out(f,"Figure_7")

def tile(ax,rr,labels,xy,norm,cmap,fmt,ne_values=None):
    vals=np.ma.masked_invalid(np.array(rr,float))
    pal=cmap.copy();pal.set_bad(LIGHT)
    im=ax.imshow(vals,aspect="auto",interpolation="nearest",cmap=pal,norm=norm)
    ax.set_yticks(range(len(labels)),labels)
    ax.set_xticks(range(len(xy)),xy)
    ax.tick_params(axis="both",length=0,pad=3,labelsize=5.7)
    for sp in ax.spines.values():sp.set_visible(False)
    for j,row in enumerate(rr):
        for i,v in enumerate(row):
            s="NE" if not np.isfinite(v) else fmt(v)
            if ne_values and (j,i) in ne_values:s+="*"
            rgba=pal(norm(v)) if np.isfinite(v) else mpl.colors.to_rgba(LIGHT)
            contrast=sum(np.array(rgba[:3])*[.2126,.7152,.0722])
            ax.text(i,j,s,va="center",ha="center",fontsize=5.6,color=INK if contrast>.55 else "white")
    return im

def coverage_and_fairness():
    h=134;f=make(h)
    head(f,h,4,5,"a","Squared-weight coverage for 13 axis–trait pairs")
    f.text(10/180,1-10/h,"Percent of source squared dosage weight retained",fontsize=6.2)
    ax=axes(f,h,27,15,146,43);numbers=[];ats=set()
    labels=[f"{g}\n{d}%" for d in (80,90) for g in "ABCDE"]
    for j,k in enumerate(order):
        row=[]
        for i,(d,g) in enumerate((a,b) for a in (80,90) for b in "ABCDE"):
            r=coverage[(*k,g,f"prefix{d}")];row.append(float(r["weight2_coverage"])*100)
            if r["mask_status"]!="OK":ats.add((j,i))
            log(supp,"S5a",r)
        numbers.append(row)
    cv=LinearSegmentedColormap.from_list("coverage",["#f4f5f4","#a1c9c5","#2c6d68"])
    tile(ax,numbers,TRAITS,labels,mpl.colors.Normalize(55,100),cv,lambda z:f"{z:.1f}",ats)
    ax.axvline(4.5,lw=2.1,color="white")
    f.text(27/180,1-69/h,"* Coverage below the stated threshold",fontsize=5.8)
    head(f,h,4,76,"b","Matched factor-score difference across SNP and LD designs")
    bx=axes(f,h,27,83,146,41); rr=[]
    designs=DESIGNS+["90% · EUR"]
    xlabels=["80%\nPan","Natural\nEUR","Common\nSNPs","Equal\ncount","Top weight\nremoved","90%\nPan","80%\nEUR","90%\nEUR"]
    for k in order:
        vv=[]
        for d in designs:
            r=for_design(k,"B_minus_A",d)
            vv.append(num(r));log(supp,"S5b",r or dict(axis=k[0],trait=k[1],status="NE"),display_design=d)
        rr.append(vv)
    diff_palette=LinearSegmentedColormap.from_list("diff",["#a75831","#faf9f6","#286192"])
    mx=max(abs(v) for row in rr for v in row if np.isfinite(v))
    tile(bx,rr,TRAITS,xlabels,TwoSlopeNorm(vmin=-mx,vcenter=0,vmax=mx),diff_palette,lambda x:f"{x:+.3f}")
    out(f,"Supplementary_Figure_5")

def conditional_and_baselines():
    h=169;f=make(h)
    head(f,h,4,5,"a","Comparison with the target single-trait score")
    legend(f,h,94,5,[key(G,"o","B − E"),key(T,"s","C+D − E")])
    ax=axes(f,h,27,11,145,42); a=[]
    rows(ax,TRAITS)
    for y,k in enumerate(order):
        for m,c,s,oy in (("B_minus_E",G,"o",-.18),("CD_minus_E",T,"s",.18)):
            r=at(k,m);marker(ax,r,y+oy,c,s,ne=True);a.append(r);log(supp,"S6a",r)
    ranges(ax,a);ax.set_xlabel("Difference in summary-association index",labelpad=2)
    head(f,h,4,66,"b","Sensitivity of the additional-signal contrasts")
    subds=["80% · Pan","Equal SNP count","Top weight removed","90% · Pan","80% · EUR","90% · EUR"]
    short=["80%\nPan","Equal\ncount","Top weight\nremoved","90%\nPan","80%\nEUR","90%\nEUR"]
    p=LinearSegmentedColormap.from_list("diff2",["#a75831","#faf9f6","#17786f"])
    tables=[]
    for mode in ("CD_minus_C","D_given_C"):
        b=[]
        for k in order:
            cells=[]
            for d in subds:
                r=for_design(k,mode,d);cells.append(num(r));log(supp,"S6b",r or dict(axis=k[0],trait=k[1],status="NE"),display_design=d,display_contrast=mode)
            b.append(cells)
        tables.append(b)
    mx=max(abs(v) for t in tables for r in t for v in r if np.isfinite(v))
    for t,xpos,tt,labels in zip(tables,(23,102),("C+D − C","D | C"),(TRAITS,[""]*13)):
        x=axes(f,h,xpos,74,71,39);tile(x,t,labels,short,TwoSlopeNorm(vmin=-mx,vcenter=0,vmax=mx),p,lambda z:f"{z:+.3f}")
        f.text((xpos+35.5)/180,1-70/h,tt,ha="center",fontsize=6.5)
    head(f,h,4,126,"c","Sensitivity to chromosome deletion")
    legend(f,h,103,126,[key(INK,"o","80% Pan estimate"),
        Line2D([],[],color=GRAY,linewidth=.9,label="Deletion range")])
    ds=[r for r in robustness if r["design"].startswith("delete_chr_") and not is_ne(r)]
    win=("B_minus_A","CD_minus_C","D_given_C")
    locations=[]; low=min(num(r) for r in ds); high=max(num(r) for r in ds)
    for j,(m,xpos,subtitle,c) in enumerate(zip(win,(27,77,127),("B − A","C+D − C","D | C"),(P,G,T))):
        df=axes(f,h,xpos,134,43,27)
        rows(df,TRAITS if j==0 else [""]*len(TRAITS))
        f.text((xpos+21.5)/180,1-131/h,subtitle,ha="center",fontsize=6)
        for y,k in enumerate(order):
            pull=[r for r in ds if (r["axis"],r["trait"],r["contrast"])==(*k,m)]
            if not pull:
                df.text(.98,y,"NE",transform=df.get_yaxis_transform(),ha="right",va="center",fontsize=5.25,color=MID)
                log(supp,"S6c",dict(axis=k[0],trait=k[1],contrast=m,status="NE",design="all_deletions"))
                continue
            lo=min(num(r) for r in pull); hi=max(num(r) for r in pull)
            df.plot([lo,hi],[y,y],color=GRAY,lw=.8,solid_capstyle="round")
            nominal=num(at(k,m))
            if np.isfinite(nominal):df.plot(nominal,y,marker="o",ms=2.5,color=c)
            for r in pull:log(supp,"S6c",r)
            log(supp,"S6c",at(k,m),display_design="80% Pan comparison")
        df.set_xlim(low-.01,high+.008)
        df.xaxis.set_major_locator(MaxNLocator(nbins=3))
    f.text(.555,1-167/h,"Summary-association index",ha="center",va="center",fontsize=6)
    out(f,"Supplementary_Figure_6")

if __name__=="__main__":
    figure7()
    coverage_and_fairness()
    conditional_and_baselines()
    save_tsv(OUT/"FIGURE_7_SOURCE_DATA.tsv",main)
    save_tsv(OUT/"SOURCE_DATA/SUPPLEMENTARY_FIGURES_5_6.tsv",supp)
    print("Figure source rows",dict(Counter(r["panel"] for r in main+supp)))
