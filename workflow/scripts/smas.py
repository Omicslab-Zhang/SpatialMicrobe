"""Score and filter microbial count matrices by spatial aggregation."""

import argparse
import csv
import gzip
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd
from sklearn.neighbors import NearestNeighbors

from visium import read_barcodes

MIN_COMPONENT_SIZE = 4
MIN_POSITIVE_SPOTS = 5
PIXEL_COORDS = ["pxl_row_in_fullres", "pxl_col_in_fullres"]


def delimiter(path):
    suffixes = Path(path).suffixes
    return "," if ".csv" in [suffix.lower() for suffix in suffixes] else "\t"


def read_matrix(path):
    separator = delimiter(path)
    opener = gzip.open if Path(path).suffix.lower() == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        header = next(csv.reader(stream, delimiter=separator), [])
    if len(header) < 2 or any(not value for value in header[1:]):
        raise ValueError("The count matrix must have an ID column and at least one labeled count column")
    if len(set(header[1:])) != len(header) - 1:
        raise ValueError("The count matrix has duplicate column identifiers")
    table = pd.read_csv(path, sep=separator, dtype={0: str}, keep_default_na=False)
    ids = table.iloc[:, 0]
    if not ids.is_unique or (ids == "").any():
        raise ValueError("The count matrix has duplicate or empty row identifiers")
    counts = table.iloc[:, 1:].apply(pd.to_numeric, errors="raise")
    counts.columns = header[1:]
    counts.index = pd.Index(ids, name=header[0] or None)
    if not np.isfinite(counts.to_numpy(dtype=float)).all() or (counts < 0).any().any():
        raise ValueError("The count matrix contains non-finite or negative counts")
    return counts


def read_coordinates(path):
    positions = pd.read_csv(path, sep=delimiter(path), dtype={"barcode": str}, keep_default_na=False)
    if "barcode" not in positions:
        raise ValueError("The coordinate table needs a barcode column with spot or bin IDs")
    if not set(PIXEL_COORDS).issubset(positions) and {"x", "y"}.issubset(positions):
        positions = positions.rename(columns={"y": PIXEL_COORDS[0], "x": PIXEL_COORDS[1]})
    if not set(PIXEL_COORDS).issubset(positions):
        raise ValueError("Provide x and y or the two Space Ranger full-resolution pixel columns")
    if (positions.barcode == "").any() or not positions.barcode.is_unique:
        raise ValueError("The coordinate table has duplicate or empty barcode identifiers")
    if "in_tissue" not in positions:
        positions["in_tissue"] = 1
    if not positions.in_tissue.isin([0, 1]).all():
        raise ValueError("in_tissue must contain 0 or 1")
    tissue = positions.in_tissue == 1
    if not np.isfinite(positions.loc[tissue, PIXEL_COORDS].to_numpy(dtype=float)).all():
        raise ValueError("In-tissue coordinates must be finite numbers")
    return positions


def build_graph(coords):
    neighbors = NearestNeighbors(n_neighbors=min(6, len(coords))).fit(coords)
    indices = neighbors.kneighbors(coords, return_distance=False)
    graph = nx.Graph()
    graph.add_nodes_from(range(len(coords)))
    graph.add_edges_from((i, j) for i, adjacent in enumerate(indices) for j in adjacent if i != j)
    return graph


def component_sizes(graph, positive):
    return [len(nodes) for nodes in nx.connected_components(graph.subgraph(positive))
            if len(nodes) >= MIN_COMPONENT_SIZE]


def calculate(matrix, positions, barcodes, permutations, seed):
    tissue = positions.loc[positions.in_tissue == 1].set_index("barcode")
    ordered = [barcode for barcode in barcodes if barcode in tissue.index]
    if not ordered:
        raise ValueError("No filtered barcodes have in-tissue spatial coordinates")
    coords = tissue.loc[ordered, PIXEL_COORDS].to_numpy(dtype=float)
    graph = build_graph(coords)
    rng = np.random.RandomState(seed)
    records = []
    for taxon, row in matrix.reindex(columns=ordered, fill_value=0).iterrows():
        positive = np.flatnonzero(row.to_numpy() >= 1)
        n = len(positive)
        sizes = component_sizes(graph, positive)
        total = sum(sizes)
        exceedances = 0
        if n:
            for _ in range(permutations):
                permuted = rng.choice(len(ordered), n, replace=False)
                exceedances += sum(component_sizes(graph, permuted)) >= total
        score = (1 - (exceedances + 1) / (permutations + 1)) if n >= MIN_POSITIVE_SPOTS else 0
        lcf = total / len(ordered) if n >= MIN_POSITIVE_SPOTS else 0
        lcf_positive = total / n if n >= MIN_POSITIVE_SPOTS else 0
        records.append((taxon, n, len(sizes), lcf, score, lcf_positive, score))
    columns = ("Microbe", "PositiveSpots", "ValidClusters", "LCF", "PermutationScore",
               "LCF_pos", "PermutationScore_pos")
    result = pd.DataFrame.from_records(records, columns=columns)
    powers = {"raw": 1, "sqrt": 1/2, "cuberoot": 1/3, "4throot": 1/4, "5throot": 1/5, "6throot": 1/6}
    for name, power in powers.items():
        for normalized in ("", "_pos"):
            lcf = result["LCF" + normalized]
            if name != "raw":
                lcf = lcf.pow(power)
                result[f"LCF{normalized}_{name}"] = lcf
            result[f"SMAS{normalized}_{name}"] = (lcf + result["PermutationScore" + normalized]) / 2
    return result.sort_values("SMAS_sqrt", ascending=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("matrix", help="TSV or CSV counts, with unique microbe and spot/bin IDs")
    parser.add_argument("positions", help="Coordinate table with barcode, x, y and optional in_tissue")
    parser.add_argument("barcodes", nargs="?", help="Optional barcode whitelist in scoring order")
    parser.add_argument("scores", help="Output CSV path for SMAS scores")
    parser.add_argument("filtered", help="Output TSV path for the retained microbial count rows")
    parser.add_argument("--transpose", action="store_true", help="Input has spots/bins in rows and microbes in columns")
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--permutations", type=int, default=300)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--threshold", type=float, default=0)
    parser.add_argument("--score-column", default="SMAS_pos_raw")
    args = parser.parse_args()
    if args.permutations < 1 or not 0 <= args.threshold <= 1:
        parser.error("Use at least one permutation and a threshold between 0 and 1")
    counts = read_matrix(args.matrix)
    if args.transpose:
        counts = counts.T.rename_axis("Microbe")
    positions = read_coordinates(args.positions)
    barcodes = read_barcodes(args.barcodes) if args.barcodes else list(counts.columns)
    if not args.barcodes:
        missing = counts.columns.difference(positions.barcode)
        if len(missing):
            raise ValueError(f"Missing coordinates for {len(missing)} matrix IDs, including {missing[0]!r}")
    result = calculate(counts, positions, barcodes, args.permutations, args.seed)
    result.insert(0, "Sample_ID", args.sample_id)
    if args.score_column not in result or not args.score_column.startswith("SMAS"):
        parser.error(f"Unknown SMAS score column: {args.score_column}")
    accepted = result.loc[result[args.score_column] > args.threshold, "Microbe"]
    result.to_csv(args.scores, index=False)
    counts.loc[accepted].to_csv(args.filtered, sep="\t")
    print(f"Scored {len(result)} microbes; retained {len(accepted)} with {args.score_column} > {args.threshold}")


if __name__ == "__main__":
    main()
