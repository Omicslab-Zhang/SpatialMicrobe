"""Join PathSeq YP alignments to Space Ranger CB/UB tags and count unique UMIs."""

import argparse
import csv
from collections import defaultdict

import pysam

from counts import count_matrix
from visium import read_barcodes


def read_taxonomy(path):
    genera = {}
    with open(path, encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if not {"tax_id", "taxonomy", "type", "name"}.issubset(reader.fieldnames or []):
            raise ValueError(f"Unexpected PathSeq scores header: {path}")
        for entry in reader:
            lineage = entry["taxonomy"]
            if "|" not in lineage:
                continue
            # Match the repository's UMI annotator lineage convention.
            genus = next((name for name in reversed(lineage.split("|"))
                          if "_" not in name or "unclassified" in name), None)
            if genus:
                genera[entry["tax_id"]] = genus
    return genera


def build(args):
    barcodes = read_barcodes(args.barcodes)
    whitelist = set(barcodes)
    genera = read_taxonomy(args.scores)
    hits = {}
    if genera:
        with pysam.AlignmentFile(args.annotated, "rb", check_sq=False) as bam:
            for read in bam.fetch(until_eof=True):
                if read.has_tag("YP"):
                    hits[read.query_name] = (read.get_tag("YP"), read.mapping_quality)

    best = {}
    if hits:
        with pysam.AlignmentFile(args.bam, "rb", check_sq=False) as bam:
            for read in bam.fetch(until_eof=True):
                hit = hits.get(read.query_name)
                if not hit or not read.is_unmapped or not read.has_tag("CB") or not read.has_tag("UB"):
                    continue
                barcode = read.get_tag("CB")
                if barcode not in whitelist:
                    continue
                key = barcode, read.get_tag("UB")
                taxids, score = hit
                if key not in best or score > best[key][0]:
                    best[key] = (score, {genera[taxid] for taxid in taxids.split(",") if taxid in genera})
    counts = defaultdict(lambda: defaultdict(int))
    for (barcode, umi), (_, candidates) in best.items():
        if len(candidates) == 1:
            counts[next(iter(candidates))][barcode] += 1
    count_matrix(counts, barcodes, args.matrix)
    with open(args.legacy, "w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        taxa = sorted(counts)
        writer.writerow(["barcode", *taxa])
        observed = {barcode for entries in counts.values() for barcode in entries}
        for barcode in barcodes:
            if barcode in observed:
                writer.writerow([barcode, *(counts[taxon].get(barcode, 0) for taxon in taxa)])
    print(f"{len(hits)} PathSeq-tagged read names, {len(best)} matched spot/UMI pairs, "
          f"{sum(sum(row.values()) for row in counts.values())} unambiguous UMIs")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("bam", "annotated", "scores", "barcodes", "matrix", "legacy"):
        parser.add_argument(key)
    build(parser.parse_args())


if __name__ == "__main__":
    main()
