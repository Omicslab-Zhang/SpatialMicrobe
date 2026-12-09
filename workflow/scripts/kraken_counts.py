"""Build species matrices and roll up species-level reads by Kraken2 genus."""

import argparse
import csv
import re
from collections import defaultdict

from counts import TAGGED_READ, count_matrix, named_counts
from visium import read_barcodes

TAXID = re.compile(r"\(taxid (\d+)\)$")
EXCLUDED_LINEAGES = {"33208", "33090"}


def report_taxonomy(report):
    names = {}
    ranks = {}
    genus_ids = {}
    lineage = []
    excluded = set()
    with open(report, encoding="utf-8") as stream:
        for line in stream:
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 6:
                raise ValueError("Expected the standard 6-column Kraken2 report")
            _, _, _, rank, taxid, label = fields
            depth = len(label) - len(label.lstrip())
            while lineage and lineage[-1][0] >= depth:
                lineage.pop()
            unwanted = taxid in EXCLUDED_LINEAGES or bool(lineage and lineage[-1][1])
            genus = taxid if rank == "G" else (lineage[-1][2] if lineage else None)
            lineage.append((depth, unwanted, genus))
            if unwanted:
                excluded.add(taxid)
            ranks[taxid] = rank
            names[taxid] = label.strip()
            genus_ids[taxid] = genus
    return names, ranks, genus_ids, excluded


def load_exclusions(filename):
    with open(filename, encoding="utf-8-sig") as stream:
        for line in stream:
            fields = line.strip().split("\t")
            if not fields or not fields[0] or fields[0].startswith("#"):
                continue
            taxid = fields[0] if len(fields) == 1 else fields[1]
            if taxid.strip().isdigit():
                yield taxid.strip()


def load_combined_exclusions(filename):
    taxids = set()
    genus_names = set()
    with open(filename, encoding="utf-8-sig", newline="") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        if rows.fieldnames != ["taxid", "genus_name"]:
            raise ValueError(f"Expected taxid and genus_name columns in {filename}")
        for row in rows:
            taxid = (row["taxid"] or "").strip()
            name = row["genus_name"]
            if not taxid.isdigit() or name is None or None in row:
                raise ValueError(f"Invalid exclusion at {filename}:{rows.line_num}")
            taxids.add(taxid)
            if name.strip():
                genus_names.add(name.strip())
    return taxids, genus_names


def curated_taxonomy(path):
    with open(path, encoding="utf-8-sig", newline="") as stream:
        return {row["taxID"]: (row["name"], row["higher_ID"], row["rank"])
                for row in csv.DictReader(stream)}


def ancestor_genus(taxid, taxonomy):
    seen = set()
    while taxid in taxonomy and taxid not in seen:
        seen.add(taxid)
        _, parent, rank = taxonomy[taxid]
        if rank == "genus":
            return taxid
        taxid = parent
    return None


def build(args):
    barcodes = read_barcodes(args.barcodes)
    allowed = set(barcodes)
    names, ranks, genus_ids, excluded = report_taxonomy(args.report)
    excluded_genera = set()
    if args.exclusions:
        excluded, excluded_genera = load_combined_exclusions(args.exclusions)
    else:
        if args.exclude:
            excluded = set(load_exclusions(args.exclude))
        if args.exclude_genus_names:
            with open(args.exclude_genus_names, encoding="utf-8-sig") as stream:
                excluded_genera = {line.split("\t", 1)[0].strip() for line in stream}
    species = defaultdict(lambda: defaultdict(int))
    with open(args.assignments, encoding="utf-8") as stream:
        for line in stream:
            status, name, classification, *_ = line.rstrip("\n").split("\t")
            if status != "C":
                continue
            match = TAGGED_READ.search(name)
            tax = TAXID.search(classification)
            taxid = tax[1] if tax else classification
            if match and taxid not in excluded and ranks.get(taxid, "").startswith("S"):
                species[taxid][match[1]] += 1

    if args.taxonomy:
        taxonomy = curated_taxonomy(args.taxonomy)
        if taxonomy:
            genus_ids = {taxid: ancestor_genus(taxid, taxonomy) for taxid in species}
            relevant = set(species) | (set(genus_ids.values()) - {None})
            names = {taxid: taxonomy[taxid][0] for taxid in relevant if taxid in taxonomy}

    genus = defaultdict(lambda: defaultdict(int))
    for taxid, spots in species.items():
        parent = genus_ids.get(taxid)
        if parent and parent not in excluded:
            for spot, n in spots.items():
                genus[parent][spot] += n
    species_on_tissue = {taxid: {spot: n for spot, n in spots.items() if spot in allowed}
                         for taxid, spots in species.items()}
    for counts, name, named_path, ids_path in (
            (genus, "G", args.genus, args.genus_ids),
            (species_on_tissue, "S", args.species, args.species_ids)):
        count_matrix(counts, barcodes, ids_path)
        named = named_counts(counts, names)
        if name == "G":
            named = {taxon: spots for taxon, spots in named.items() if taxon not in excluded_genera}
        taxa = count_matrix(named, barcodes, named_path, args.min_spots)
        print(f"{name}: {taxa} named taxa across {len(barcodes)} filtered spots")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("assignments", "report", "barcodes", "genus", "species", "genus_ids", "species_ids"):
        parser.add_argument(name)
    parser.add_argument("min_spots", type=int)
    parser.add_argument("--exclusions", default="", help="Combined taxid and genus_name TSV")
    parser.add_argument("--exclude", default="")
    parser.add_argument("--taxonomy", default="")
    parser.add_argument("--exclude-genus-names", default="")
    args = parser.parse_args()
    if args.exclusions and (args.exclude or args.exclude_genus_names):
        parser.error("--exclusions cannot be combined with --exclude or --exclude-genus-names")
    build(args)


if __name__ == "__main__":
    main()
