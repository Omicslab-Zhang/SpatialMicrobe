"""Normalize Space Ranger input and stream CB/UB-tagged unmapped reads."""

import argparse
import csv
import gzip
import re
import subprocess
from pathlib import Path

FIELDNAMES = ("barcode", "in_tissue", "array_row", "array_col",
              "pxl_row_in_fullres", "pxl_col_in_fullres")
HOMOPOLYMER = re.compile(r"([ACGTN])\1{6}")
CB = re.compile(r"[ACGT]+-1\Z")
UB = re.compile(r"[ACGT]+\Z")


def read_barcodes(filename):
    path = Path(filename)
    if path.suffix == ".h5":
        import h5py

        with h5py.File(path, "r") as h5:
            values = h5["matrix/barcodes"].asstr()[:].tolist()
    else:
        opener = gzip.open if path.suffix == ".gz" else open
        with opener(path, "rt", encoding="utf-8") as stream:
            values = [line.strip() for line in stream if line.strip()]
    if not values or len(values) != len(set(values)):
        raise ValueError(f"Empty or duplicate barcode list in {path}")
    return values


def read_positions(filename):
    with open(filename, encoding="utf-8-sig", newline="") as stream:
        first = next(csv.reader(stream), [])
        stream.seek(0)
        if first and first[0] == "barcode":
            reader = csv.DictReader(stream)
            if not set(FIELDNAMES).issubset(reader.fieldnames or []):
                raise ValueError(f"Invalid Space Ranger tissue positions header: {filename}")
        else:
            reader = csv.DictReader(stream, fieldnames=FIELDNAMES)
        return list(reader)


def write_barcodes(barcodes, filename):
    with open(filename, "w", encoding="utf-8") as output:
        output.writelines(f"{barcode}\n" for barcode in barcodes)


def prepare_barcodes(in_barcodes, out_barcodes):
    barcodes = read_barcodes(in_barcodes)
    write_barcodes(barcodes, out_barcodes)
    print(f"Loaded {len(barcodes)} filtered barcodes")


def write_positions(barcodes, in_positions, out_positions):
    rows = read_positions(in_positions)
    by_barcode = {row["barcode"]: row for row in rows}
    if len(by_barcode) != len(rows):
        raise ValueError("Tissue positions contain duplicate barcodes")
    if not any(b in by_barcode and by_barcode[b]["in_tissue"] == "1" for b in barcodes):
        raise ValueError("No filtered Space Ranger barcodes overlap the in-tissue positions")
    with open(out_positions, "w", encoding="utf-8", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=FIELDNAMES, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Loaded {len(barcodes)} filtered barcodes and {len(rows)} spatial positions")


def prepare_positions(in_barcodes, in_positions, out_positions):
    write_positions(read_barcodes(in_barcodes), in_positions, out_positions)


def prepare(in_barcodes, in_positions, out_barcodes, out_positions):
    barcodes = read_barcodes(in_barcodes)
    write_positions(barcodes, in_positions, out_positions)
    write_barcodes(barcodes, out_barcodes)


def extract(bam, fasta):
    import pysam

    total = 0
    unmapped = 0
    retained = 0
    with pysam.AlignmentFile(bam, "rb", check_sq=False) as reads, \
            open(fasta, "w", encoding="ascii") as output:
        for read in reads.fetch(until_eof=True):
            total += 1
            if read.reference_id != -1:
                continue
            unmapped += 1
            if not read.has_tag("CB") or not read.has_tag("UB"):
                continue
            barcode, umi = read.get_tag("CB"), read.get_tag("UB")
            sequence = read.query_sequence
            if not sequence or not CB.fullmatch(barcode) or not UB.fullmatch(umi):
                continue
            if HOMOPOLYMER.search(sequence):
                continue
            output.write(f">{read.query_name}|CB:Z:{barcode}|UB:Z:{umi}\n{sequence}\n")
            retained += 1
    print(f"BAM records={total}; unplaced={unmapped}; retained after tag and homopolymer filters={retained}")


def subtract(binary, prefix, source, target, threads):
    with open(target, "w", encoding="ascii") as output:
        if not Path(source).stat().st_size:
            return
        command = [binary, "-x", prefix, "-f", "-U", source, "-p", str(threads)]
        retained = 0
        with subprocess.Popen(command, stdout=subprocess.PIPE, text=True, encoding="ascii") as aligner:
            for line in aligner.stdout:
                if line.startswith("@"):
                    continue
                fields = line.split("\t", 10)
                if int(fields[1]) & 4:
                    output.write(f">{fields[0]}\n{fields[9]}\n")
                    retained += 1
            if aligner.wait() != 0:
                raise subprocess.CalledProcessError(aligner.returncode, command)
    print(f"Retained {retained} reads after T2T host subtraction")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    stage = commands.add_parser("prepare")
    for name in ("in_barcodes", "in_positions", "out_barcodes", "out_positions"):
        stage.add_argument(name)
    stage = commands.add_parser("barcodes")
    stage.add_argument("in_barcodes")
    stage.add_argument("out_barcodes")
    stage = commands.add_parser("positions")
    for name in ("in_barcodes", "in_positions", "out_positions"):
        stage.add_argument(name)
    stage = commands.add_parser("extract")
    stage.add_argument("bam")
    stage.add_argument("fasta")
    stage = commands.add_parser("subtract")
    for name in ("binary", "prefix", "source", "target"):
        stage.add_argument(name)
    stage.add_argument("threads", type=int)
    args = vars(parser.parse_args())
    action = args.pop("action")
    {"prepare": prepare, "barcodes": prepare_barcodes, "positions": prepare_positions,
     "extract": extract, "subtract": subtract}[action](**args)


if __name__ == "__main__":
    main()
