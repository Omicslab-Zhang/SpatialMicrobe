# Microbial identification

Start with aligned Space Ranger or compatible Cell Ranger outputs. Choose Kraken2, PathSeq, SMTa or a combination. If you already have microbial counts, go to [standalone SMAS](smas.md).

## Install and prepare samples

Run from the repository root on Linux.

```bash
CONDA_CHANNEL_PRIORITY=strict conda env create -f environment.yml
conda activate spatialmicrobe
cp config/config.example.yaml config/config.yaml
cp config/samples.example.tsv config/samples.tsv
```

In `config/config.yaml`, set `samples: config/samples.tsv`, choose `methods` and fill in the corresponding `references`. The sample sheet is tab-separated with one unique `sample_id` and one `outs_dir` per row. Each output directory supplies the BAM and filtered barcode list. Optional columns `bam`, `barcodes` and `positions` override file discovery for that row.

| Input | Where the workflow looks |
|---|---|
| BAM | `possorted_genome_bam.bam`, with corrected `CB` and `UB` tags. The Kraken2 and SMTa extractors use the classic Visium `-1` barcode suffix. |
| Filtered barcode list | `filtered_feature_bc_matrix/barcodes.tsv.gz`, its plain TSV equivalent, or `filtered_feature_bc_matrix.h5`. |
| Coordinates for SMAS | `spatial/tissue_positions.csv` or legacy `spatial/tissue_positions_list.csv`. For ordinary Cell Ranger data, supply separately mapped spatial coordinates for the cell barcodes before running SMAS. |

## Download reference databases

Prepare the references for the selected branches. For reproducibility, record the reference versions and checksums.

| Branch | Configuration and resources |
|---|---|
| Kraken2 | Set `references.kraken2.db` to the PlusPF directory containing `hash.k2d`, `opts.k2d` and `taxo.k2d`. Build a Bowtie2 index from the CHM13 FASTA with `bowtie2-build CHM13.fa CHM13`, then set `references.kraken2.host_bowtie2_prefix` to the index prefix. [Kraken2 indexes](https://benlangmead.github.io/aws-indexes/k2) · [CHM13 assemblies](https://github.com/marbl/CHM13) |
| PathSeq | Fill the five `references.pathseq` fields with the host BWA image and k-mer file, microbial BWA image and sequence dictionary, and taxonomy database. Use the microbial files from the same resource set. If the dictionary is missing, generate it from the matching FASTA with `gatk CreateSequenceDictionary -R microbe.fa -O microbe.dict`. [Broad resource archives](https://gatk.broadinstitute.org/hc/en-us/community/posts/13824112399003-GATK-pathseq-reference-database-availability) |
| SMTa | Set `references.smta.src` to the upstream SMTa checkout's `src/` directory and `references.smta.blast_db` to the BLAST nucleotide index prefix, e.g. `databases/blast/nt`. Keep the database volumes together for a full run. [SMTa source](https://github.com/affinis/SMTa) · [NCBI BLAST databases](https://www.ncbi.nlm.nih.gov/sites/books/NBK569850/?report=reader) |

For externally installed tools, set their paths under `executables`. The PathSeq validation used Java 8 with GATK 4.3.0.0. If another Java is active, put the Java 8 `bin` directory first for the PathSeq run. See [the validation record](../VALIDATION.md).

## Run identification

Use `genus_matrices` for count matrices. Use `all` instead to include SMAS when `smas.enabled: true` and coordinates are available.

```bash
snakemake genus_matrices --configfile config/config.yaml --cores 16 --dry-run
snakemake genus_matrices --configfile config/config.yaml --cores 16 --rerun-incomplete
```

### PathSeq and SMTa on a small BAM

Copy your sample sheet to `config/samples.small.tsv` and add a `bam` column pointing to a small BAM subset. Retain the original sample's filtered barcode list and coordinates in `outs_dir` or via the override columns. Set the PathSeq and SMTa reference paths in `config/config.yaml`. Then run both branches and SMAS in a separate output directory.

```bash
snakemake all --configfile config/config.yaml --cores 16 --rerun-incomplete \
  --config 'methods=["pathseq","smta"]' samples=config/samples.small.tsv output_dir=results/small
```

Use `'methods=["pathseq"]'` or `'methods=["smta"]'` to run one branch. PathSeq defaults to a 60 bp minimum clipped length. To repeat the 45 bp comparison, set `min_clipped_read_length: 45` under the `pathseq` block and use a new `output_dir`. [96-record validation results](../VALIDATION.md#pathseq-and-smta)

## Use the study's Kraken2 filters

Download the archive and checksum to the repository root. The study preset reads `animals_plantae_exclusions.tsv` and `taxDB_data_rev.csv` from `references/kraken2/`. [Filter archive](https://github.com/Omicslab-Zhang/SpatialMicrobe/releases/download/filters-v2/spatialmicrobe_kraken2_filters_v2.tar.gz) · [SHA-256](https://github.com/Omicslab-Zhang/SpatialMicrobe/releases/download/filters-v2/spatialmicrobe_kraken2_filters_v2.tar.gz.sha256) · [Filter fields and defaults in Chinese](../INPUTS_AND_FILTERING.zh-CN.md#直接复用研究组的过滤文件)

```bash
sha256sum -c spatialmicrobe_kraken2_filters_v2.tar.gz.sha256
tar -xzf spatialmicrobe_kraken2_filters_v2.tar.gz
snakemake genus_matrices \
  --configfile config/config.yaml config/kraken2.study.example.yaml \
  --cores 16 --rerun-incomplete
```

## Outputs and methods

Matrices are stored under `results/<sample_id>/<method>/` by default. Rows are taxa and columns are filtered barcodes. A sample with no retained taxa yields a header-only matrix.

| Step | Main files |
|---|---|
| Kraken2 | `kraken2.tsv`, `kraken2_report.tsv`, genus and species read-count matrices and taxid versions. The branch subtracts CHM13 alignments before classification. |
| PathSeq | `pathseq.bam`, `output.pathseq.txt`, `genus_counts.tsv` and `visium.raw_matrix.genus.csv`. The matrix counts unambiguous UMIs by genus. |
| SMTa | `unmapped.nonpolyB.blast.tsv`, `SMT_summary.txt`, `matrix.mdx` and named genus and species UMI matrices. |
| SMAS | `smas_genus.csv` and `genus_smas_filtered.tsv`. See [SMAS inputs and scoring](smas.md). |

Per-sample logs and benchmarks are in `logs/` and `benchmarks/` under the sample directory.

## Post-SMAS analysis methods

See the [plotting guide](plotting.md) for commands and [analysis methods](plotting-methods.md) for calculations and optional cell-type deconvolution.
