"""Draw an editable schematic for the SpatialMicrobe quick start."""

import argparse
import re
from pathlib import Path

import matplotlib as mpl
from matplotlib.figure import Figure
from matplotlib.patches import Circle, FancyArrowPatch, Rectangle


INK, GRAY = "#1A2530", "#526372"
TEAL, PURPLE = "#087268", "#5D4C86"
PALE, RULE = "#E1F2EC", "#BFCDD1"
HOST = "#385E87"
CLUSTERED = {(1, 0), (1, 1), (2, 0), (2, 1), (3, 0), (3, 1)}
SHUFFLED = {(0, 0), (0, 4), (1, 2), (2, 3), (3, 0), (3, 4)}


def text(ax, xy, content, size, *, color=INK, weight="normal", align="left"):
    ax.text(*xy, content, fontsize=max(10.75, size), color=color, weight=weight,
            ha=align, va="center", linespacing=1.35)


def arrow(ax, start, end, color=GRAY, *, dashed=False):
    ax.add_patch(FancyArrowPatch(start, end, arrowstyle="-|>", mutation_scale=11,
                                 lw=1.2, color=color, linestyle="--" if dashed else "-"))


def draw_matrix(ax, x, y, rows):
    patterns = ((1, 1, 1, 1, 1, 1, 0), (1, 1, 1, 0, 1, 1, 1), (0, 0, 1, 0, 1, 1, 0))
    for row, name in enumerate(rows):
        text(ax, (x - 9, y + row * 23 + 8), name, 9, align="right")
        for col, positive in enumerate(patterns[row]):
            ax.add_patch(Rectangle((x + col * 19, y + row * 23), 16, 16,
                                   facecolor=TEAL if positive else PALE,
                                   edgecolor=TEAL if positive else RULE, lw=0.7))


def draw_spots(ax, x, y, positives, color, connected=False):
    if connected:
        for row, col in positives:
            for rr, cc in ((row + 1, col), (row, col + 1)):
                if (rr, cc) in positives:
                    ax.plot([x + col * 15, x + cc * 15], [y + row * 15, y + rr * 15], color=color, lw=1.3)
    for row in range(4):
        for col in range(5):
            positive = (row, col) in positives
            ax.add_patch(Circle((x + col * 15, y + row * 15), 3.55 if positive else 2.45,
                                facecolor=color if positive else "white", edgecolor=color if positive else GRAY,
                                linewidth=0.8, zorder=4))


def draw_upstream(ax):
    text(ax, (40, 114), "1  GENERATE A MICROBIAL GENUS MATRIX", 9, color=TEAL, weight="bold")
    text(ax, (40, 151), "Spatial experiment", 14, weight="bold")
    inputs = [(181, "Spatial transcriptomics reads"), (207, "Histology image"), (233, "Host reference genome")]
    for y, item in inputs:
        ax.add_patch(Circle((46, y), 3.3, facecolor="white", edgecolor=TEAL, linewidth=1.05))
        text(ax, (60, y), item, 10.5, color=GRAY)
    arrow(ax, (252, 198), (290, 198))

    text(ax, (312, 151), "Align and split reads", 14, weight="bold")
    text(ax, (312, 181), "QC and alignment", 10.5, color=GRAY)
    text(ax, (312, 207), "Space / Cell Ranger → BAM", 10.1, color=GRAY)
    text(ax, (312, 233), "Split reads by host alignment", 10.5, color=GRAY)
    ax.plot([546, 553, 553], [198, 198, 152], lw=1.2, color=GRAY)
    ax.vlines(553, 198, 242, colors=GRAY, lw=1.2)
    arrow(ax, (553, 152), (602, 152), HOST)
    arrow(ax, (553, 242), (602, 242), TEAL)

    text(ax, (626, 127), "HOST CONTEXT", 8.75, color=HOST, weight="bold")
    text(ax, (626, 152), "Host-mapped reads", 14, weight="bold")
    text(ax, (626, 177), "Spatial host gene counts for optional deconvolution", 10.5, color=GRAY)

    text(ax, (626, 216), "MICROBIAL INPUT", 8.75, color=TEAL, weight="bold")
    text(ax, (626, 242), "Initially unmapped reads", 14, weight="bold")
    text(ax, (626, 267), "Recheck host alignments and classify with Kraken2, PathSeq or SMTa", 10.1, color=GRAY)
    text(ax, (626, 290), "Summarize genus counts by spot or cell barcode", 10.1, color=GRAY)


def draw_downstream(ax):
    ax.hlines(528, 40, 1100, colors=RULE, lw=1)
    text(ax, (40, 554), "3  SELECT DOWNSTREAM ANALYSES", 10, color=TEAL, weight="bold")
    text(ax, (350, 554), "Use retained counts with optional host expression and cell-type estimates", 10, color=GRAY)
    columns = (
        ("Tissue and spot QC", "Counts and positive spots", "TrackPlot", "Cluster-ordered tracks"),
        ("Spatial maps", "Microbial and host features", "Correlation", "Spot-wise Spearman ranks"),
        ("Detection by cluster", "Positive / eligible spots", "Cell type and microbe", "Adjusted rank associations"),
        ("Gene expression", "Cluster means within gene", "Compare regions", "Detection in two clusters"),
    )
    for j, column in enumerate(columns):
        x = 40 + j * 267
        for row in range(2):
            y = 590 + row * 66
            ax.vlines(x, y - 8, y + 25, colors=TEAL if row == 0 else HOST, lw=2.6)
            text(ax, (x + 10, y), column[2 * row], 13, weight="bold")
            text(ax, (x + 10, y + 20), column[2 * row + 1], 10.5, color=GRAY)
    ax.hlines(700, 40, 1100, colors=RULE, lw=.8)
    text(ax, (40, 725), "OPTIONAL CELL-TYPE INPUT FOR ANALYSIS 7", 10, color=HOST, weight="bold")
    text(ax, (40, 756), "Annotated single cells + spatial host counts", 11, weight="bold")
    text(ax, (40, 793), "Existing spot fractions", 11, weight="bold")
    arrow(ax, (358, 756), (397, 756), HOST)
    arrow(ax, (358, 793), (397, 793), HOST)
    text(ax, (411, 756), "Estimate fractions (NNLS)", 11)
    text(ax, (411, 793), "Import fraction table", 11)
    ax.plot([601, 622, 622, 601], [756, 756, 793, 793], lw=1.1, color=HOST)
    arrow(ax, (622, 774), (660, 774), HOST)
    text(ax, (677, 763), "Match spot barcodes", 12, weight="bold")
    text(ax, (677, 788), "Test cell fraction versus microbial detection and count", 10.5, color=GRAY)
    ax.hlines(819, 40, 1100, colors=RULE, lw=.8)
    text(ax, (40, 845), "Outputs", 11, color=TEAL, weight="bold")
    text(ax, (125, 845), "Vector PDF, 300 dpi PNG and spot-level or summary tables (TSV)", 11)


def draw(output):
    with mpl.rc_context({"font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
                         "svg.fonttype": "none", "svg.hashsalt": "spatialmicrobe"}):
        fig = Figure(figsize=(11.4, 8.7), facecolor="white")
        ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 1140), ylim=(870, 0), aspect="equal")
        ax.set_axis_off()

        text(ax, (40, 35), "SpatialMicrobe workflow", 24, weight="bold")
        text(ax, (40, 66), "From microbial counts to SMAS filtering and spatial analysis", 11.5, color=GRAY)
        ax.hlines(90, 40, 1100, colors=RULE, lw=1.15)

        draw_upstream(ax)
        ax.hlines(311, 40, 1100, colors=RULE, lw=1)
        text(ax, (40, 336), "2  SCORE AND FILTER A MATRIX", 9, color=TEAL, weight="bold")
        text(ax, (312, 336), "Start with a microbial count matrix and matching spatial coordinates", 10, color=GRAY)

        # Localize the layout of the lower panel so upstream edits do not move its elements.
        draw_downstream(ax)
        lower = fig.add_axes([0, 0, 1, 1], xlim=(0, 1140), ylim=(756, -114), aspect="equal")
        lower.set_axis_off()
        ax = lower

        columns = [(40, "Microbial input"), (314, "Calculate SMAS"),
                   (631, "Apply a cutoff"), (878, "Filtered counts")]
        for x, heading in columns:
            text(ax, (x, 257), heading, 15, weight="bold")

        draw_matrix(ax, 84, 291, ("A", "B", "C"))
        text(ax, (40, 374), "Microbes × spots or bins", 10.25)
        text(ax, (40, 394), "with matching coordinates", 10.25, color=GRAY)
        arrow(ax, (226, 318), (285, 318))

        text(ax, (356, 285), "Observed", 9.5, color=TEAL, weight="bold", align="center")
        text(ax, (490, 285), "Permuted", 9.5, color=PURPLE, weight="bold", align="center")
        draw_spots(ax, 327, 303, CLUSTERED, TEAL, connected=True)
        draw_spots(ax, 460, 303, SHUFFLED, PURPLE)
        ax.vlines(423, 289, 358, colors=RULE, lw=1)
        text(ax, (314, 374), "Compare connected positives", 10.25)
        text(ax, (314, 394), "at fixed positive-spot count", 10.25, color=GRAY)
        arrow(ax, (549, 318), (604, 318))

        ax.hlines(326, 631, 799, colors=RULE, lw=2)
        ax.hlines(326, 715, 799, colors=TEAL, lw=2.5)
        ax.vlines(715, 310, 341, colors=GRAY, lw=1.05, linestyles="--")
        ax.scatter([658, 685, 774], [326] * 3, s=42, c=["white", "white", TEAL], edgecolors=[GRAY, GRAY, TEAL], zorder=3)
        text(ax, (631, 374), "Export scores for all microbes", 10.25)
        text(ax, (631, 394), "Keep rows with SMAS > cutoff", 10.25, color=GRAY)
        arrow(ax, (813, 318), (854, 318))

        draw_matrix(ax, 918, 315, ("A",))
        text(ax, (878, 374), "Retained microbial rows", 10.25)
        text(ax, (878, 394), "Original spatial counts", 10.25, color=GRAY)
        fig.savefig(output, facecolor="white", metadata={"Date": None} if Path(output).suffix == ".svg" else None)
        if Path(output).suffix == ".svg":
            svg = Path(output)
            content = re.sub(r"<!DOCTYPE svg[^>]*>\s*", "", svg.read_text(encoding="utf-8"))
            lines = content.splitlines()
            svg.write_bytes(("\n".join(line.rstrip() for line in lines) + "\n").encode("utf-8"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, nargs="?", default=Path(__file__).with_name("spatialmicrobe-workflow.svg"))
    draw(parser.parse_args().output)
