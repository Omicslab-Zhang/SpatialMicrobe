"""Assemble the README plate from one completed oral-cancer example run."""
import argparse
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd


def draw(folder, output):
    def table(name):
        return pd.read_csv(folder / (name + ".tsv"), sep="\t")

    qc = table("qc_spots").set_index("barcode")
    spatial = {v.feature.iloc[0]: v.set_index("barcode").loc[qc.index, "value"]
               for path in sorted(folder.glob("spatial_*.tsv"))
               for v in [pd.read_csv(path, sep="\t")]}
    image = plt.imread(Path(__file__).with_name("histology.png"))
    ink, teal, rule = "#143449", "#167c7c", "#bfd1d7"
    W, H = 1150, 745
    mpl.rcParams.update({"font.family":"DejaVu Sans", "font.size":5.6, "text.color":ink,
                         "axes.labelcolor":ink, "xtick.color":ink, "ytick.color":ink,
                         "pdf.fonttype":42})
    fig = plt.figure(figsize=(210/25.4, 210/25.4*H/W), facecolor="white")

    def axes(x,y,w,h):
        return fig.add_axes([x/W,1-(y+h)/H,w/W,h/H])

    def text(x,y,value,size=6.1,**kw):
        return fig.text(x/W,1-y/H,value,fontsize=size,va="center",**kw)

    def header(x,w,name):
        fig.add_artist(Rectangle((x/W,1-77/H),w/W,31/H,transform=fig.transFigure,
                                 fc="#dcebf0",ec="none",zorder=0))
        text(x+w/2,61,name,8,ha="center",weight="bold")

    def title(x,y,w,name):
        text(x,y,name,6.9,weight="bold")
        fig.add_artist(plt.Line2D([x/W,(x+w)/W],[1-(y+12)/H]*2,
                                  transform=fig.transFigure,color=rule,lw=.6))

    def map_ax(box, values=None, cmap="viridis", hist=False, positives=False):
        ax=axes(*box)
        if hist:
            ax.imshow(image,extent=(0,1982,2000,0),alpha=1 if values is None else .62)
        if values is not None:
            sel=values>0 if positives else np.isfinite(values)
            ax.scatter(qc.x[sel],qc.y[sel],c=values[sel],s=1.7,cmap=cmap,
                       vmin=0,vmax=max(values.max(),1e-10),linewidths=0,rasterized=True)
        ax.set(xlim=(60,1880),ylim=(1950,40),aspect="equal")
        ax.set_axis_off()

    def scale(x,y,w,cmap,left,right):
        ax=axes(x,y,w,5)
        ax.imshow(np.linspace(0,1,128)[None,:],aspect="auto",cmap=cmap)
        ax.axis("off")
        text(x,y+13,left,5.2);text(x+w,y+13,right,5.2,ha="right")

    text(10,21,"Oral squamous cell carcinoma",12,weight="bold")
    text(1140,23,f"GSE208253   /   GSM6339636     |     {len(qc):,} eligible spots",7,ha="right")
    for x,w,h in [(10,232,"Overview"),(255,557,"SpatialView"),(825,315,"Analysis")]:
        header(x,w,h)
    title(12,96,225,"Tissue histology")
    map_ax((19,114,208,194),hist=True)
    title(12,332,225,"Spatial QC")
    for x,key,cmap,name in [(12,"host_counts","GnBu","Host counts"),(127,"retained_microbe_counts","YlOrBr","Microbial counts")]:
        map_ax((x,348,104,106),np.log1p(qc[key]),cmap)
        text(x+52,466,name,5.9,ha="center")
        scale(x+12,477,80,cmap,"0",f"{qc[key].max():,.0f}")
    title(12,517,225,"Most frequently detected taxa")
    pos=table("positive_spots").sort_values("positive",ascending=False)
    for i,row in enumerate(pos.head(6).itertuples()):
        yy=546+i*23
        text(13,yy,row.microbe,5.6,style="italic")
        fig.add_artist(Rectangle((143/W,1-(yy+3.8)/H),57/W*row.positive/pos.positive.max(),
                                 7.6/H,transform=fig.transFigure,fc=teal,ec="none"))
        text(235,yy,f"{row.positive:,}",5.9,ha="right")
    text(12,703,f"Any retained taxon   {(qc.retained_microbe_counts>0).sum():,} / {len(qc):,} spots",6.0,weight="bold")
    for x,key,cmap,name in [(257,"M: Fusobacterium","magma","Fusobacterium"),(539,"G: COL1A1","Oranges","COL1A1")]:
        v=spatial[key]
        title(x,96,268,"SpatialMicrobe" if x==257 else "SpatialGene")
        text(x,124,name,7.4,style="italic",color=teal if x==257 else "#ad522d",weight="bold")
        map_ax((x,136,267,188),np.log1p(v) if x==257 else v,cmap,True,x==257)
        scale(x+38,332,190,cmap,"0",f"{v.max():g}")
    bubble=table("bubble")
    # Keep the most populated clusters for a legible summary; all clusters are in the TSVs.
    largest=bubble.groupby("cluster").eligible.first().nlargest(8).index
    clusters=sorted(largest)
    pivot=bubble.pivot(index="microbe",columns="cluster",values="percent").loc[bubble.microbe.unique(),clusters]
    title(257,381,270,"Detection by cluster")
    ax=axes(352,405,166,96)
    xx,yy=np.meshgrid(np.arange(len(clusters)),np.arange(len(pivot)))
    ax.scatter(xx,yy,s=pivot.to_numpy()*.34,c=teal,linewidths=0)
    ax.set(xticks=range(len(clusters)),xticklabels=clusters,yticks=range(len(pivot)),yticklabels=pivot.index,
           ylim=(len(pivot)-.5,-.5),xlim=(-.5,len(clusters)-.5))
    ax.tick_params(length=0,pad=2,labelsize=4.8);ax.set_frame_on(False)
    text(257,531,"Dot area = positive spots / eligible spots in cluster",5.4)
    title(539,381,266,"Expression by cluster")
    means=table("gene_cluster_means").set_index("gene")[[str(k) for k in clusters]]
    z=means.sub(means.min(axis=1),axis=0).div((means.max(axis=1)-means.min(axis=1)).replace(0,1),axis=0)
    ax=axes(593,404,204,98);ax.imshow(z,cmap="YlOrBr",aspect="auto",vmin=0,vmax=1)
    ax.set(xticks=range(len(clusters)),xticklabels=clusters,yticks=range(len(z)),yticklabels=z.index)
    ax.tick_params(length=0,pad=2,labelsize=4.8);ax.set_frame_on(False)
    text(540,531,"Within-gene mean expression",5.4);scale(700,519,98,"YlOrBr","Low","High")
    title(257,560,550,"TrackPlot")
    t=table("track").sort_values("cluster",kind="stable").reset_index(drop=True)
    tracks=["M: Fusobacterium","M: Parvimonas","M: Campylobacter","G: COL1A1","G: KRT14","G: PTPRC"]
    ax=axes(358,580,444,124)
    palette=plt.get_cmap("tab20")
    for col,(cluster,group) in enumerate(t.groupby("cluster",sort=False)):
        loc=group.index.to_numpy()
        for i,key in enumerate(tracks):
            baseline=len(tracks)-1-i
            signal=group[key].to_numpy()/t[key].max()
            ax.fill_between(loc,baseline,baseline+.88*signal,color=palette(col%20),lw=.3)
        if len(loc)>=55:
            ax.text(loc.mean(),-.32,str(cluster),fontsize=4.6,ha="center",va="top")
    ax.set(xlim=(0,len(t)),ylim=(-.65,len(tracks)),xticks=[],yticks=np.arange(len(tracks))+.30,
           yticklabels=[k[3:] for k in reversed(tracks)])
    ax.tick_params(length=0,pad=2,labelsize=5);ax.set_frame_on(False)
    text(535,715,"Spots grouped by cluster",5.2,ha="center")
    title(827,96,310,"Microbe–gene correlation")
    corr=table("correlation").set_index("feature")
    keys=["M: "+x for x in list(pivot.index)[:4]]+["G: "+x for x in ["COL1A1","KRT14","ACTA2","PTPRC"]]
    ax=axes(941,120,176,152);ax.imshow(corr.loc[keys,keys],vmin=-1,vmax=1,cmap="RdBu_r",aspect="auto")
    ax.set(xticks=range(8),xticklabels=range(1,9),yticks=range(8),yticklabels=[f"{i+1}  {k[3:]}" for i,k in enumerate(keys)])
    ax.tick_params(length=0,pad=2,labelsize=5);ax.set_frame_on(False)
    text(828,301,"Spearman ρ",5.5);scale(930,291,170,"RdBu_r","−1","+1")
    title(827,337,310,"Cell type and microbe")
    text(828,365,"Fibroblast (SPOTlight) × Fusobacterium",6.2)
    a=table("association_spots").set_index("barcode").loc[qc.index]
    map_ax((826,383,135,123),a.target,"GnBu")
    scale(842,510,99,"GnBu","0",f"{a.target.max():.2f}")
    summary=table("association").query("microbe == 'Fusobacterium'").set_index("measure")
    text(964,403,"Adjusted rank correlation",5.8,weight="bold")
    for i,(key,lab) in enumerate([("detection","Detection"),("positive_count","Positive count")]):
        r=summary.loc[key];text(965,435+44*i,lab,5.8);text(1137,435+44*i,f"{r.rho:+.3f}",6.3,ha="right",weight="bold",color=teal)
        text(965,452+44*i,f"n = {int(r.n):,} spots",5.1,color="#506476")
    title(827,560,310,"Compare regions")
    text(828,590,"Fusobacterium-positive / eligible spots",6)
    for i,r in enumerate(table("regions").query("microbe == 'Fusobacterium'").itertuples()):
        yy=626+40*i
        text(828,yy,f"Cluster {r.cluster}",6.2)
        for frac,col in [(1,"#e3ecee"),(r.percent/100,teal)]:
            fig.add_artist(Rectangle((902/W,1-(yy+4)/H),80/W*frac,8/H,transform=fig.transFigure,fc=col,ec="none"))
        text(997,yy,f"{r.positive}/{r.eligible}",6.1);text(1136,yy,f"{r.percent:.1f}%",6.5,ha="right",weight="bold")
    text(12,735,"QC and microbial map use log(1 + count) colour scales with count endpoints. Cluster summaries show the eight largest clusters.",5.1,color="#486170")
    fig.savefig(output,dpi=220)
    plt.close(fig)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("section",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    draw(args.section,args.output)
