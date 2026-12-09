"""Run the SMTa BLAST and taxonomy steps and apply its per-spot UMI voting."""

import argparse
import csv
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

from counts import TAGGED_READ, count_matrix
from visium import read_barcodes

MICROBIAL_DOMAINS = {"superkingdom_Archaea", "superkingdom_Bacteria", "superkingdom_Viruses"}


def microbial(lineage):
    domain, kingdom, *rest = lineage
    if domain in MICROBIAL_DOMAINS or kingdom == "kingdom_Fungi":
        return True
    return domain == "superkingdom_Eukaryota" and kingdom not in {
        "kingdom_Metazoa", "kingdom_Viridiplantae", "kingdom_Fungi"
    }


def label(field):
    return field.split("_", 1)[1].replace("_", " ")


def classify_reads(args):
    command = [args.binary, "-query", args.fasta, "-db", args.db, "-qcov_hsp_perc", "80",
               "-perc_identity", "80", "-outfmt", "6 qseqid staxids stitle length evalue pident qcovus",
               "-max_target_seqs", "1", "-max_hsps", "1", "-culling_limit", "1",
               "-num_threads", str(args.threads), "-out", args.blast]
    if not Path(args.fasta).stat().st_size:
        Path(args.blast).write_text("", encoding="utf-8")
    else:
        subprocess.run(command, check=True)


def blast_taxonomy(args, work):
    ids = work / "taxids.tsv"
    annotation = work / "taxonomy.tsv"
    with open(args.blast, encoding="utf-8", newline="") as hits, ids.open("w", encoding="utf-8") as output:
        for hit in csv.reader(hits, delimiter="\t"):
            if len(hit) != 7:
                raise ValueError("Expected a 7-column SMTa BLAST table")
            output.write(hit[1] + "\n")
    if ids.stat().st_size:
        source = Path(args.resources)
        with ids.open() as queries, annotation.open("w", encoding="utf-8") as output:
            subprocess.run([sys.executable, source / "querytaxa.py", source],
                           stdin=queries, stdout=output, check=True)
    else:
        annotation.touch()
    return annotation


def summarize(args):
    barcodes = read_barcodes(args.barcodes)
    whitelist = set(barcodes)
    counts = {rank: defaultdict(lambda: defaultdict(int)) for rank in ("taxid", "species", "genus")}
    votes = defaultdict(Counter)
    representatives = {}
    reads = 0
    with tempfile.TemporaryDirectory(prefix=".taxonomy-", dir=Path(args.summary).parent) as directory:
        annotation = blast_taxonomy(args, Path(directory))
        with open(args.blast, encoding="utf-8") as hits, annotation.open(encoding="utf-8") as taxa:
            hit_rows = csv.reader(hits, delimiter="\t")
            taxa_rows = csv.reader(taxa, delimiter="\t")
            for hit, taxonomy in zip(hit_rows, taxa_rows, strict=True):
                taxid, *lineage = taxonomy
                if len(lineage) != 8 or taxid != hit[1]:
                    raise ValueError("SMTa taxonomy output does not match the BLAST rows")
                match = TAGGED_READ.search(hit[0])
                if not match or match[1] not in whitelist or not microbial(lineage):
                    continue
                key = match[1], match[2]
                genus, species = map(label, lineage[-2:])
                votes[key][species] += 1
                representatives.setdefault((key, species), (taxid, genus))
                reads += 1
    collisions = 0
    for key, choices in votes.items():
        barcode, _ = key
        winners = choices.most_common(2)
        species, winning_count = winners[0]
        if len(winners) > 1 and winners[1][1] == winning_count:
            collisions += 1
            continue
        taxid, genus = representatives[key, species]
        counts["taxid"][taxid][barcode] += 1
        if species:
            counts["species"][species][barcode] += 1
        if genus:
            counts["genus"][genus][barcode] += 1
    for rank in ("species", "genus", "taxid"):
        count_matrix(counts[rank], barcodes, getattr(args, rank))
    Path(args.summary).write_text(
        f"number of candidate microbe reads: {reads}\n"
        f"number of valid microbe UMI: {len(votes) - collisions}\n"
        f"number of microbe UMI collisions: {collisions}\n"
        f"number of taxid: {len(counts['taxid'])}\n", encoding="utf-8")
    print(f"Accepted {reads} microbial BLAST reads and {len(votes) - collisions} unambiguous UMIs")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("binary", "db", "resources", "fasta", "barcodes", "blast", "summary",
                "species", "genus", "taxid"):
        parser.add_argument(key)
    parser.add_argument("threads", type=int)
    args = parser.parse_args()
    classify_reads(args)
    summarize(args)


if __name__ == "__main__":
    main()
