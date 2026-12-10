"""Plot a single spatial section from count tables and spot coordinates."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--counts", type=Path, required=True, help="Microbial raw counts, taxa by spot (TSV/CSV)")
    parser.add_argument("--coordinates", type=Path, required=True, help="Table with barcode, x, y")
    parser.add_argument("--plots", nargs="+", required=True,
                        choices="qc spatial bubble heatmap track corr association regions".split())
    parser.add_argument("--out", type=Path, required=True, help="New output directory")
    parser.add_argument("--sample", default="section", help="Section ID (also used with a SMAS score table)")
    parser.add_argument("--metadata", type=Path, help="Spot barcode, cluster, host_counts and optional cell fractions")
    parser.add_argument("--expression", type=Path, help="Host expression table, genes by spot")
    parser.add_argument("--microbes", nargs="+")
    parser.add_argument("--genes", nargs="+")
    parser.add_argument("--image", type=Path, help="Optional histology PNG")
    parser.add_argument("--image-scale", type=float, help="Multiply x and y by this factor for the PNG")
    parser.add_argument("--whitelist", type=Path, help="Eligible spot barcodes, one per line")
    parser.add_argument("--cell-proportions", type=Path, help="Optional external barcode-by-cell-type fraction table")
    target = parser.add_mutually_exclusive_group()
    target.add_argument("--cell-column", help="Cell fraction column for association")
    target.add_argument("--cluster", help="Cluster membership target for association")
    parser.add_argument("--regions", nargs=2, metavar=("FIRST","SECOND"), help="Two cluster labels")
    parser.add_argument("--scores", type=Path, help="SMAS score table for re-filtering the full count matrix")
    parser.add_argument("--threshold", type=float, help="Keep taxa with score strictly above this value")
    parser.add_argument("--score-column", default="SMAS_pos_raw")
    parser.add_argument("--point-size", type=float)
    parser.add_argument("--font-size", type=float)
    parser.add_argument("--legend-font-size", type=float)
    args = parser.parse_args()
    if (args.scores is None) != (args.threshold is None):
        parser.error("Use --scores and --threshold together.")
    if "association" in args.plots and args.cluster is None and args.cell_column is None:
        parser.error("Select --cell-column or --cluster for association.")
    paths = ("counts","coordinates","metadata","expression","whitelist","image","cell_proportions","scores")
    section = {k: str(getattr(args,k).resolve()) for k in paths if getattr(args,k) is not None}
    if args.image_scale is not None:
        section["image_scale"] = args.image_scale
    settings = {"sections": {args.sample: section}, "plots": args.plots}
    for k in ("microbes","genes","regions","threshold","score_column","font_size","legend_font_size","point_size"):
        if getattr(args,k) is not None:
            settings[k] = getattr(args,k)
    if args.cell_column is not None or args.cluster is not None:
        settings["association"] = ({"cell_column":args.cell_column} if args.cell_column is not None
                                   else {"cluster":args.cluster})
    script = Path(__file__).resolve().parent / "workflow/scripts/downstream.R"
    args.out.parent.mkdir(parents=True, exist_ok=True)
    env = {**os.environ, "SPATIALMICROBE_PYTHON": os.environ.get("SPATIALMICROBE_PYTHON",sys.executable)}
    with tempfile.TemporaryDirectory() as temp:
        config = Path(temp) / "settings.json"
        config.write_text(json.dumps(settings), encoding="utf-8")
        try:
            proc = subprocess.run(["Rscript","--vanilla",str(script),str(config),str(args.out.resolve())],env=env)
        except FileNotFoundError:
            parser.exit(1, "Rscript was not found. Activate the environment from environment.plots.yml.\n")
        return proc.returncode


if __name__ == "__main__":
    raise SystemExit(main())
