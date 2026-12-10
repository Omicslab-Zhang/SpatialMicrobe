"""Render the post-SMAS matrix with SpatialMicrobeDB's Scanpy TrackPlot."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from anndata import AnnData


def format_cluster_legend(axis, size):
    """Stagger labels on narrow clusters using the website's tick-padding approach."""
    axis.tick_params(axis="x", labelsize=size)
    axis.set_xlabel("Cluster", fontsize=size)
    axis.figure.canvas.draw()
    renderer = axis.figure.canvas.get_renderer()
    occupied = []
    for tick in axis.xaxis.get_major_ticks():
        bounds = tick.label1.get_window_extent(renderer)
        row = next((i for i, right in enumerate(occupied) if right + 3 <= bounds.x0),
                   len(occupied))
        if row == len(occupied):
            occupied.append(bounds.x1)
        else:
            occupied[row] = bounds.x1
        tick.set_pad(3 + row * (size + 3))


def render(source, font_size, legend_font_size):
    table = pd.read_csv(source, sep="\t", dtype={"barcode": str, "cluster": str},
                        keep_default_na=False).set_index("barcode")
    cluster = table.pop("cluster")
    names = table.columns.str.slice(3)
    # Preserve both signals when a microbial and host feature have the same name.
    names = [key if duplicate or name == "seurat_clusters" else name
             for key, name, duplicate in zip(table.columns, names, names.duplicated(keep=False))]
    groups = sorted(cluster.unique(), key=int) if cluster.str.isdigit().all() else sorted(cluster.unique())
    obs = pd.DataFrame({"seurat_clusters": pd.Categorical(cluster, categories=groups)},
                       index=table.index)
    adata = AnnData(table.to_numpy(dtype=float), obs=obs, var=pd.DataFrame(index=names))

    # The website reuses a section's saved dendrogram when present. A TSV has
    # no saved tree: compute Scanpy's tree on the supplied feature matrix.
    means = table.groupby(cluster, sort=False).mean().to_numpy()
    dendrogram = len(groups) > 1 and len(names) > 1 and bool(np.all(np.ptp(means, axis=1) > 0))
    if dendrogram:
        sc.tl.dendrogram(adata, groupby="seurat_clusters", use_rep="X")

    with plt.rc_context({"font.size": font_size, "pdf.fonttype": 42}):
        axes = sc.pl.tracksplot(adata, names, groupby="seurat_clusters",
                                dendrogram=dendrogram, show=False,
                                figsize=(max(9, len(groups) * .62), max(4, 2 + len(names) * .67)))
        fig = plt.gcf()
        try:
            for ax in fig.axes:
                ax.tick_params(labelsize=font_size)
                ax.xaxis.label.set_size(font_size)
                ax.yaxis.label.set_size(font_size)
                for label in ax.texts:
                    label.set_fontsize(font_size)
            # Scanpy uses a categorical colour ribbon as the track legend.
            group_ax = axes.get("groupby_ax")
            if group_ax is not None:
                format_cluster_legend(group_ax, legend_font_size)
            for suffix in ("pdf", "png"):
                fig.savefig(source.with_suffix("." + suffix), dpi=300, bbox_inches="tight")
        finally:
            plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", type=Path)
    parser.add_argument("font_size", type=float)
    parser.add_argument("legend_font_size", type=float)
    args = parser.parse_args()
    render(args.table, args.font_size, args.legend_font_size)
