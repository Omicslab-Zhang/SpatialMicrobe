"""Estimate spot composition from annotated single-cell raw counts."""
import argparse
import csv
import gzip
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread
from scipy.optimize import nnls


def identifiers(values, label):
    index = pd.Index(values)
    if index.empty or index.has_duplicates or any(not str(v).strip() for v in index):
        raise ValueError(f"Expected unique, nonempty {label}")
    return index


def read_counts(path):
    """Return raw counts (genes x barcodes), retaining sparse 10x input."""
    if path.is_dir():
        def component(name):
            plain = path / name
            return plain if plain.is_file() else path / (name + ".gz")

        features = pd.read_csv(component("features.tsv"), sep="\t", header=None,
                               dtype=str, keep_default_na=False)
        barcodes = pd.read_csv(component("barcodes.tsv"), sep="\t", header=None,
                               dtype=str, keep_default_na=False)[0]
        matrix = sparse.csc_matrix(mmread(component("matrix.mtx")), dtype=float)
        if matrix.shape != (len(features), len(barcodes)):
            raise ValueError(f"10x feature/barcode dimensions disagree in {path}")
        keep = features[2].eq("Gene Expression").to_numpy()
        genes = features.loc[keep, 0]
        matrix = matrix[keep, :]
    else:
        sep = "," if path.name.lower().removesuffix(".gz").endswith(".csv") else "\t"
        opener = gzip.open if path.suffix == ".gz" else open
        with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
            header = next(csv.reader(stream, delimiter=sep))
        barcodes = header[1:]
        table = pd.read_csv(path, sep=sep, dtype={header[0]: str}, keep_default_na=False)
        genes = table.iloc[:, 0]
        matrix = sparse.csc_matrix(table.iloc[:, 1:].to_numpy(dtype=float))
    values = matrix.data
    if not np.isfinite(values).all() or (values < 0).any() or (values != np.floor(values)).any():
        raise ValueError(f"Supply nonnegative raw integer host counts in {path}")
    return matrix, identifiers(genes, "gene IDs"), identifiers(barcodes, "barcodes")


def estimate(reference, labels, spatial, eligible, output):
    ref, ref_genes, cells = read_counts(reference)
    spots, spot_genes, barcodes = read_counts(spatial)
    annotation = pd.read_csv(labels, sep="\t", dtype=str, keep_default_na=False)
    annotation.index = identifiers(annotation["barcode"], "annotation barcodes")
    if not cells.isin(annotation.index).all():
        raise ValueError("Provide a cell_type label for every reference barcode")
    types = annotation.loc[cells, "cell_type"]
    if types.str.strip().eq("").any() or types.isin(["barcode", "NA"]).any():
        raise ValueError("Empty or reserved cell_type label")
    shared = ref_genes.intersection(spot_genes, sort=False)
    ref = ref[ref_genes.get_indexer(shared), :]
    spots = spots[spot_genes.get_indexer(shared), :]
    # Exclude reference cells with no captured counts in this gene space.
    valid = np.asarray(ref.sum(axis=0)).ravel() > 0
    names = sorted(types.unique())
    codes = pd.Categorical(types[valid], categories=names).codes
    n = np.bincount(codes, minlength=len(names))
    if len(names) < 2 or (n == 0).any():
        raise ValueError("Need at least two labelled types, each with shared-gene counts")
    membership = sparse.csr_matrix((1.0 / n[codes], (np.flatnonzero(valid), codes)),
                                   shape=(len(cells), len(names)))
    signatures = (ref @ membership).toarray()
    if np.linalg.matrix_rank(signatures) < len(names):
        raise ValueError("Shared-gene reference profiles cannot distinguish all cell types")
    # QR reduces every NNLS fit to a small system with the same minimizer.
    q, r = np.linalg.qr(signatures, mode="reduced")
    wanted = identifiers(pd.read_csv(eligible, sep="\t", dtype=str,
                                     keep_default_na=False)["barcode"], "eligible barcodes")
    positions = barcodes.get_indexer(wanted)
    if (positions < 0).all():
        raise ValueError("No eligible spot barcodes match the spatial host matrix")
    fractions = np.full((len(wanted), len(names)), np.nan)
    status = np.full(len(wanted), "missing_barcode", dtype=object)
    valid_rows = np.flatnonzero(positions >= 0)
    observed = spots[:, positions[valid_rows]]
    projected = observed.T @ q
    depths = np.asarray(observed.sum(axis=0)).ravel()
    for row, b, depth in zip(valid_rows, projected, depths):
        if depth == 0:
            status[row] = "zero_shared_counts"
            continue
        weights, _ = nnls(r, b)
        total = weights.sum()
        status[row] = "ok" if total > 0 else "no_reference_signal"
        if total > 0:
            fractions[row] = weights / total
    frame = pd.DataFrame(fractions, index=wanted, columns=names)
    # Drop floating-point noise in equal mixture weights before downstream ranking.
    frame.to_csv(output / "cell_proportions.tsv", sep="\t", index_label="barcode",
                 na_rep="NA", float_format="%.14g")
    pd.DataFrame({"barcode": wanted, "status": status}).to_csv(
        output / "deconvolution_qc.tsv", sep="\t", index=False)
    pd.DataFrame({"cell_type": names, "reference_cells_used": n,
                  "shared_genes": len(shared)}).to_csv(
        output / "deconvolution_reference.tsv", sep="\t", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("reference", "labels", "spatial", "eligible", "output"):
        parser.add_argument(field, type=Path)
    estimate(**vars(parser.parse_args()))
