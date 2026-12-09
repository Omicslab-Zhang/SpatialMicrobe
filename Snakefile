import csv
import re
from pathlib import Path

BASE = Path(workflow.basedir)
configfile: str(BASE / "config" / "config.example.yaml")

SCRIPTS = BASE / "workflow" / "scripts"
METHODS = tuple(config["methods"])
AVAILABLE = ("kraken2", "pathseq", "smta")
if not METHODS or len(set(METHODS)) != len(METHODS) or set(METHODS) - set(AVAILABLE):
    raise ValueError("methods must list one or more of kraken2, pathseq and smta exactly once")

OUT = Path(config["output_dir"]).resolve()
if any(mark in str(OUT) for mark in "{}"):
    raise ValueError("output_dir cannot contain braces")
REF = config["references"]
TOOLS = config.get("executables", {})
THREADS = config["threads"]
SCORE = config["smas"]
if not 0 <= float(config["kraken2"]["confidence"]) <= 1:
    raise ValueError("kraken2.confidence must be between 0 and 1")
if int(config["min_positive_spots"]) < 1:
    raise ValueError("min_positive_spots must be at least 1")

with open(config["samples"], encoding="utf-8-sig", newline="") as stream:
    table = csv.DictReader(stream, delimiter="\t")
    if not {"sample_id", "outs_dir"}.issubset(table.fieldnames or []):
        raise ValueError("Sample manifest must include sample_id and outs_dir")
    SAMPLES = {}
    for row in table:
        sample = row["sample_id"].strip()
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", sample) or sample in SAMPLES:
            raise ValueError(f"Invalid or duplicate sample_id: {sample!r}")
        if not row["outs_dir"].strip():
            raise ValueError(f"Missing outs_dir for {sample}")
        SAMPLES[sample] = row
if not SAMPLES:
    raise ValueError("The sample manifest is empty")


def tool(name):
    executable = TOOLS.get(name, name)
    return str(Path(executable).expanduser()) if "/" in executable else executable


def checked(candidate, label):
    p = Path(candidate).expanduser().resolve()
    if not p.is_file():
        raise ValueError(f"Missing {label}: {p}")
    return str(p)


def optional_reference(method, key):
    value = REF[method].get(key)
    return [checked(value, f"{method}.{key}")] if value else []


def visium(wildcards, field, candidates):
    row = SAMPLES[wildcards.sample]
    if row.get(field):
        return checked(row[field], f"{wildcards.sample} {field}")
    outs = Path(row["outs_dir"]).expanduser().resolve()
    for filename in candidates:
        if (outs / filename).is_file():
            return str(outs / filename)
    raise ValueError(f"{wildcards.sample}: could not find {field} under {outs}; "
                     f"looked for {', '.join(candidates)}")


def bam(wc):
    return visium(wc, "bam", ["possorted_genome_bam.bam"])


def barcodes(wc):
    return visium(wc, "barcodes", ["filtered_feature_bc_matrix/barcodes.tsv.gz",
                                  "filtered_feature_bc_matrix/barcodes.tsv",
                                  "filtered_feature_bc_matrix.h5"])


def positions(wc):
    return visium(wc, "positions", ["spatial/tissue_positions.csv",
                                   "spatial/tissue_positions_list.csv"])


def bowtie_indices(wc):
    prefix = Path(REF["kraken2"]["host_bowtie2_prefix"]).expanduser().resolve()
    for ext in (".bt2", ".bt2l"):
        paths = [Path(f"{prefix}.{part}{ext}") for part in ("1", "2", "3", "4", "rev.1", "rev.2")]
        if all(path.is_file() for path in paths):
            return [str(path) for path in paths]
    raise ValueError(f"Incomplete Bowtie2 index for {prefix}")


def result(name):
    return str(OUT / "{sample}" / name)


def blast_index(wildcards):
    prefix = str(Path(REF["smta"]["blast_db"]).expanduser().resolve())
    alias = Path(prefix + ".nal")
    if alias.is_file():
        return [str(alias)]
    return [checked(prefix + ext, "SMTa BLAST index") for ext in (".nin", ".nsq", ".nhr")]


def final_targets():
    files = []
    for sample in SAMPLES:
        for method in METHODS:
            base = OUT / sample / method
            files.append(str(base / "genus_counts.tsv"))
            if method in ("kraken2", "smta"):
                files.append(str(base / "species_counts.tsv"))
            if SCORE["enabled"]:
                files.extend(str(base / name) for name in ("smas_genus.csv", "genus_smas_filtered.tsv"))
    return files


def genus_targets():
    return [str(OUT / sample / method / "genus_counts.tsv")
            for sample in SAMPLES for method in METHODS]


wildcard_constraints:
    sample="[A-Za-z0-9][A-Za-z0-9_.-]*",
    method="kraken2|pathseq|smta"


rule all:
    input:
        final_targets()


rule genus_matrices:
    input:
        genus_targets()


rule prepare_barcodes:
    input:
        barcodes=barcodes
    output:
        barcodes=result("visium/barcodes.tsv")
    params:
        script=str(SCRIPTS / "visium.py")
    log:
        result("logs/prepare_barcodes.log")
    shell:
        "python {params.script:q} barcodes {input.barcodes:q} {output.barcodes:q} > {log:q} 2>&1"


rule prepare_visium:
    input:
        barcodes=result("visium/barcodes.tsv"),
        positions=positions
    output:
        positions=result("visium/tissue_positions.csv")
    params:
        script=str(SCRIPTS / "visium.py")
    log:
        result("logs/prepare_visium.log")
    shell:
        "python {params.script:q} positions {input.barcodes:q} {input.positions:q} "
        "{output.positions:q} > {log:q} 2>&1"


rule extract_unmapped:
    input:
        bam=bam
    output:
        fasta=result("visium/unmapped_cbub.fasta")
    params:
        script=str(SCRIPTS / "visium.py")
    log:
        result("logs/extract_unmapped.log")
    shell:
        "python {params.script:q} extract {input.bam:q} {output.fasta:q} > {log:q} 2>&1"


rule subtract_t2t:
    input:
        fasta=result("visium/unmapped_cbub.fasta"),
        index=bowtie_indices
    output:
        fasta=result("kraken2/t2t_unmapped.fasta")
    params:
        bowtie2=tool("bowtie2"),
        prefix=lambda wc: str(Path(REF["kraken2"]["host_bowtie2_prefix"]).expanduser().resolve()),
        script=str(SCRIPTS / "visium.py")
    threads: THREADS["bowtie2"]
    log:
        result("logs/subtract_t2t.log")
    benchmark:
        result("benchmarks/subtract_t2t.tsv")
    shell:
        "python {params.script:q} subtract {params.bowtie2:q} {params.prefix:q} "
        "{input.fasta:q} {output.fasta:q} {threads} > {log:q} 2>&1"


rule classify_kraken2:
    input:
        fasta=result("kraken2/t2t_unmapped.fasta"),
        db=lambda wc: [checked(Path(REF["kraken2"]["db"]) / fn, "Kraken2 database")
                       for fn in ("hash.k2d", "opts.k2d", "taxo.k2d")]
    output:
        assignments=result("kraken2/kraken2.tsv"),
        report=result("kraken2/kraken2_report.tsv")
    params:
        binary=tool("kraken2"),
        db=lambda wc: str(Path(REF["kraken2"]["db"]).expanduser().resolve()),
        confidence=float(config["kraken2"]["confidence"]),
        mmap="--memory-mapping" if config["kraken2"].get("memory_mapping") else ""
    threads: THREADS["kraken2"]
    resources:
        mem_mb=config["memory_mb"]["kraken2"]
    log:
        result("logs/kraken2.log")
    benchmark:
        result("benchmarks/kraken2.tsv")
    shell:
        """
        if test -s {input.fasta:q}; then
            {params.binary:q} --db {params.db:q} --threads {threads} --confidence {params.confidence} \
                {params.mmap} --use-names --output {output.assignments:q} --report {output.report:q} \
                {input.fasta:q} > {log:q} 2>&1
        else
            printf 'No reads remain after host subtraction.\n' > {log:q}
            : > {output.assignments:q}
            : > {output.report:q}
        fi
        """


rule kraken2_matrices:
    input:
        assignments=result("kraken2/kraken2.tsv"),
        report=result("kraken2/kraken2_report.tsv"),
        barcodes=result("visium/barcodes.tsv"),
        combined_exclusions=lambda wc: optional_reference("kraken2", "exclusions"),
        excludes=lambda wc: optional_reference("kraken2", "exclude_taxids"),
        taxonomy=lambda wc: optional_reference("kraken2", "taxonomy_names"),
        exclude_genus=lambda wc: optional_reference("kraken2", "exclude_genus_names")
    output:
        genus=result("kraken2/genus_counts.tsv"),
        species=result("kraken2/species_counts.tsv"),
        genus_ids=result("kraken2/genus_taxid_counts.tsv"),
        species_ids=result("kraken2/species_taxid_counts.tsv")
    params:
        script=str(SCRIPTS / "kraken_counts.py"),
        combined_exclusions=lambda wc, input: input.combined_exclusions[0] if input.combined_exclusions else "",
        exclude=lambda wc, input: input.excludes[0] if input.excludes else "",
        taxonomy=lambda wc, input: input.taxonomy[0] if input.taxonomy else "",
        exclude_genus=lambda wc, input: input.exclude_genus[0] if input.exclude_genus else "",
        min_spots=int(config["min_positive_spots"])
    log:
        result("logs/kraken2_matrices.log")
    shell:
        "python {params.script:q} {input.assignments:q} {input.report:q} {input.barcodes:q} "
        "{output.genus:q} {output.species:q} {output.genus_ids:q} {output.species_ids:q} "
        "{params.min_spots} --exclude={params.exclude:q} --taxonomy={params.taxonomy:q} "
        "--exclusions={params.combined_exclusions:q} "
        "--exclude-genus-names={params.exclude_genus:q} > {log:q} 2>&1"


rule classify_pathseq:
    input:
        bam=bam,
        host=lambda wc: checked(REF["pathseq"]["host_bwa_image"], "PathSeq host BWA image"),
        kmers=lambda wc: checked(REF["pathseq"]["host_kmers"], "PathSeq host k-mers"),
        microbe=lambda wc: checked(REF["pathseq"]["microbe_bwa_image"], "PathSeq microbial BWA image"),
        dictionary=lambda wc: checked(REF["pathseq"]["microbe_dict"], "PathSeq microbial dictionary"),
        taxonomy=lambda wc: checked(REF["pathseq"]["taxonomy"], "PathSeq taxonomy database")
    output:
        bam=result("pathseq/pathseq.bam"),
        scores=result("pathseq/output.pathseq.txt")
    params:
        gatk=tool("gatk"),
        java=f"-Xmx{int(config['pathseq']['heap_gb'])}g",
        min_length=int(config["pathseq"]["min_clipped_read_length"]),
        spark_tmp=lambda wc: str(OUT / wc.sample / "pathseq" / "spark_tmp")
    threads: THREADS["pathseq"]
    resources:
        mem_mb=config["memory_mb"]["pathseq"]
    log:
        result("logs/pathseq.log")
    benchmark:
        result("benchmarks/pathseq.tsv")
    shell:
        """
        mkdir -p {params.spark_tmp:q}
        {params.gatk:q} --java-options {params.java:q} PathSeqPipelineSpark --input {input.bam:q} \
            --filter-bwa-image {input.host:q} --kmer-file {input.kmers:q} \
            --min-clipped-read-length {params.min_length} --is-host-aligned false --filter-duplicates false \
            --microbe-bwa-image {input.microbe:q} --microbe-dict {input.dictionary:q} \
            --taxonomy-file {input.taxonomy:q} --min-score-identity 0.7 \
            --bam-partition-size 268435456 --spark-master 'local[{threads}]' \
            --conf spark.sql.shuffle.partitions=4 --conf spark.default.parallelism=4 \
            --conf spark.shuffle.sort.bypassMergeThreshold=1 --conf spark.local.dir={params.spark_tmp:q} \
            --output {output.bam:q} --scores-output {output.scores:q} > {log:q} 2>&1
        """


rule pathseq_matrix:
    input:
        bam=bam,
        annotated=result("pathseq/pathseq.bam"),
        scores=result("pathseq/output.pathseq.txt"),
        barcodes=result("visium/barcodes.tsv")
    output:
        matrix=result("pathseq/genus_counts.tsv"),
        legacy=result("pathseq/visium.raw_matrix.genus.csv")
    params:
        script=str(SCRIPTS / "pathseq_counts.py")
    log:
        result("logs/pathseq_matrix.log")
    shell:
        "python {params.script:q} {input.bam:q} {input.annotated:q} {input.scores:q} "
        "{input.barcodes:q} {output.matrix:q} {output.legacy:q} > {log:q} 2>&1"


rule classify_smta:
    input:
        fasta=result("visium/unmapped_cbub.fasta"),
        barcodes=result("visium/barcodes.tsv"),
        db=blast_index,
        taxonomy=lambda wc: [checked(Path(REF["smta"]["src"]) / name, "SMTa taxonomy resource")
                             for name in ("querytaxa.py", "taxid2higherTaxid.tsv",
                                          "taxid2taxclass.tsv", "taxid2taxname.tsv")]
    output:
        blast=result("smta/unmapped.nonpolyB.blast.tsv"),
        summary=result("smta/SMT_summary.txt"),
        species=result("smta/species_counts.tsv"),
        genus=result("smta/genus_counts.tsv"),
        taxids=result("smta/matrix.mdx")
    params:
        script=str(SCRIPTS / "smta_counts.py"),
        binary=tool("blastn"),
        db=lambda wc: str(Path(REF["smta"]["blast_db"]).expanduser().resolve()),
        resources=lambda wc: str(Path(REF["smta"]["src"]).expanduser().resolve())
    threads: THREADS["smta"]
    resources:
        mem_mb=config["memory_mb"]["smta"]
    log:
        result("logs/smta.log")
    benchmark:
        result("benchmarks/smta.tsv")
    shell:
        "python {params.script:q} {params.binary:q} {params.db:q} {params.resources:q} "
        "{input.fasta:q} {input.barcodes:q} {output.blast:q} {output.summary:q} "
        "{output.species:q} {output.genus:q} {output.taxids:q} {threads} > {log:q} 2>&1"


rule smas:
    input:
        matrix=result("{method}/genus_counts.tsv"),
        positions=result("visium/tissue_positions.csv"),
        barcodes=result("visium/barcodes.tsv")
    output:
        scores=result("{method}/smas_genus.csv"),
        filtered=result("{method}/genus_smas_filtered.tsv")
    params:
        script=str(SCRIPTS / "smas.py"),
        nperm=int(SCORE["permutations"]),
        seed=int(SCORE["seed"]),
        threshold=float(SCORE["threshold"]),
        column=SCORE["score_column"]
    log:
        result("logs/smas_{method}.log")
    shell:
        "python {params.script:q} {input.matrix:q} {input.positions:q} {input.barcodes:q} "
        "{output.scores:q} {output.filtered:q} --sample-id {wildcards.sample:q} "
        "--permutations {params.nperm} --seed {params.seed} --score-column {params.column:q} "
        "--threshold {params.threshold} > {log:q} 2>&1"
