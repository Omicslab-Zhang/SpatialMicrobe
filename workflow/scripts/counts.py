"""Write count matrices with taxa as rows and filtered spots as columns."""

import csv
import re
from collections import defaultdict

TAGGED_READ = re.compile(r"\|CB:Z:([^|]+)\|UB:Z:([^|]+)$")
EXCLUDED_NAME = re.compile(r"^synthetic|unclassified|uncultured|environmental samples",
                           re.IGNORECASE)


def count_matrix(counts, barcodes, target, minimum_spots=1):
    taxa = sorted(taxon for taxon, spots in counts.items() if len(spots) >= minimum_spots)
    with open(target, "w", encoding="utf-8", newline="") as output:
        writer = csv.writer(output, delimiter="\t")
        writer.writerow(["Microbe", *barcodes])
        for taxon in taxa:
            writer.writerow([taxon, *(counts[taxon].get(barcode, 0) for barcode in barcodes)])
    return len(taxa)


def named_counts(counts, names):
    result = defaultdict(lambda: defaultdict(int))
    for taxid, spots in counts.items():
        name = names.get(taxid)
        if name and not EXCLUDED_NAME.match(name):
            for spot, count in spots.items():
                result[name][spot] += count
    return result
