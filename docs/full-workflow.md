# Generate a microbial genus matrix

This Snakemake workflow creates microbial count matrices from 10x Space Ranger or compatible `cellranger count` outputs. It supports Kraken2, GATK PathSeq and SMTa as independent methods. With matching spatial coordinates it can also calculate genus-level spatial microbial aggregation scores (SMAS).

If you already have a microbial count matrix and spatial coordinates, start with [standalone SMAS](../README.md#calculate-smas-from-an-existing-matrix).

## Install the software

Run from the checkout root on Linux. The Conda environment installs Python 3.11, Snakemake 7.32.4, Bowtie2 2.5, Kraken2 2.1.3, GATK 4.3.0.0 with Java, BLAST+ 2.15 and the Python libraries used for matrix handling and SMAS. The executables are in `.envs/spatialmicrobe/bin/` after installation. [Bioconda setup](https://bioconda.github.io/)

```bash
CONDA_CHANNEL_PRIORITY=strict conda env create \
  --prefix "$PWD/.envs/spatialmicrobe" --file environment.yml
conda activate "$PWD/.envs/spatialmicrobe"
cp config/config.example.yaml config/config.yaml
cp config/samples.example.tsv config/samples.tsv
```

If you already have the tools installed elsewhere, activate that environment or set full paths under `executables`. For example, set `kraken2: /opt/kraken2/bin/kraken2` within that map. The SMTa branch also requires the `src/` directory from an SMTa checkout. [Upstream SMTa repository](https://github.com/affinis/SMTa)

For the study's Kraken2 filters, extract the downloaded archive from the repository root. The preset uses `animals_plantae_exclusions.tsv` for both taxid and historical genus-name exclusions, and `taxDB_data_rev.csv` for taxonomy. [Download the filter archive](https://github.com/Omicslab-Zhang/SpatialMicrobe/releases/download/filters-v2/spatialmicrobe_kraken2_filters_v2.tar.gz)

```bash
tar -xzf spatialmicrobe_kraken2_filters_v2.tar.gz
snakemake genus_matrices \
  --configfile config/config.yaml config/kraken2.study.example.yaml \
  --cores 16 --rerun-incomplete
```

## Prepare Space Ranger or Cell Ranger samples

Set `samples: config/samples.tsv` in the copied configuration and replace the example row with one row per sample. The `sample_id` must be unique. The `outs_dir` points to the existing `outs` directory. Paths are interpreted relative to the working directory unless absolute. Optional manifest columns `bam`, `barcodes` and `positions` override discovery for a sample.

The genus-only target looks for `possorted_genome_bam.bam` and a filtered barcode list under `filtered_feature_bc_matrix/` or `filtered_feature_bc_matrix.h5`. The BAM needs corrected `CB` and `UB` tags on eligible reads. The Kraken2 and SMTa extractors use sequence barcodes with the `-1` suffix. With ordinary Cell Ranger data the result is a genus-by-cell matrix. Space Ranger supplies spot barcodes. [Cell Ranger BAM tags](https://www.10xgenomics.com/support/software/cell-ranger/latest/analysis/outputs/cr-outputs-bam) · [Space Ranger output documentation](https://www.10xgenomics.com/support/software/space-ranger/latest/tutorials/outputs/output-overview)

To run SMAS within Snakemake, provide matching spatial positions in `spatial/tissue_positions.csv` or the older headerless `spatial/tissue_positions_list.csv`. The `positions` column can point to a compatible coordinate table. Ordinary Cell Ranger outputs contain cell barcodes. Use the independent SMAS route when you have separately mapped spatial coordinates for those barcodes.

## Download reference databases

Set `methods` to one or more of `kraken2`, `pathseq` and `smta`. Download only the references for the selected branches. The example config uses the directories below. You can change these paths and set threads and memory for your indexes and machine.

| Reference | Example path | Preparation |
|---|---|---|
| Kraken2 PlusPF | `databases/kraken2/pluspf` | Extract a PlusPF archive into this directory so it contains `hash.k2d`, `opts.k2d` and `taxo.k2d`. Set `references.kraken2.db` to the directory. The study used PlusPF with confidence 0.05. [Kraken2 indexes and archive checksums](https://benlangmead.github.io/aws-indexes/k2) |
| CHM13 for Bowtie2 | `databases/chm13/CHM13` | Download the assembly FASTA, place or decompress it as `databases/chm13/CHM13.fa`, and run `bowtie2-build databases/chm13/CHM13.fa databases/chm13/CHM13`. Set `references.kraken2.host_bowtie2_prefix` to the index prefix. [CHM13 assemblies](https://github.com/marbl/CHM13) |
| GATK PathSeq | `databases/pathseq/` | Extract the PathSeq host, microbial and taxonomy resources. Map the host BWA image and k-mer file plus the microbial BWA image, sequence dictionary and taxonomy database to the five `references.pathseq` keys. If the microbial archive provides a FASTA without a dictionary, create its dictionary with `gatk CreateSequenceDictionary -R path/to/microbe.fa -O path/to/microbe.dict`. Keep the microbial files from a single reference set. [Broad PathSeq downloads](https://software.broadinstitute.org/pathseq/Downloads.html) · [Resource archive locations](https://gatk.broadinstitute.org/hc/en-us/community/posts/13824112399003-GATK-pathseq-reference-database-availability) |
| BLAST nucleotide database for SMTa | `databases/blast/nt` | Run `mkdir -p databases/blast` and `(cd databases/blast && update_blastdb.pl --decompress nt)`. Set `references.smta.blast_db` to the `nt` prefix. Keep all volumes together. [NCBI BLAST database downloads](https://www.ncbi.nlm.nih.gov/sites/books/NBK569850/?report=reader) |
| SMTa taxonomy resources | `vendor/SMTa/src` | Run `git clone https://github.com/affinis/SMTa.git vendor/SMTa`. Point `references.smta.src` to the checkout's `src/` directory, which contains `querytaxa.py`, `taxid2higherTaxid.tsv`, `taxid2taxclass.tsv` and `taxid2taxname.tsv`. [Upstream SMTa repository](https://github.com/affinis/SMTa) |

Broad lists `pathseq_host.tar.gz`, `pathseq_microbe.tar.gz` and `pathseq_taxonomy.tar.gz` under `gs://gatk-best-practices/pathseq/resources/`. Use the filenames from the extracted archives in `config/config.yaml`. [Broad's cloud resource locations](https://gatk.broadinstitute.org/hc/en-us/community/posts/13824112399003-GATK-pathseq-reference-database-availability)

To reproduce a run, record the exact archive versions and checksums and reuse the same host and classifier database snapshots. A different snapshot of PlusPF or `nt` can change classifications.

## Use the study's Kraken2 filters

Download the archive and its checksum to the repository root. After extraction, the study preset reads two data files from `references/kraken2/`. [Download the archive](https://github.com/Omicslab-Zhang/SpatialMicrobe/releases/download/filters-v2/spatialmicrobe_kraken2_filters_v2.tar.gz) · [SHA-256](https://github.com/Omicslab-Zhang/SpatialMicrobe/releases/download/filters-v2/spatialmicrobe_kraken2_filters_v2.tar.gz.sha256)

```bash
sha256sum -c spatialmicrobe_kraken2_filters_v2.tar.gz.sha256
tar -xzf spatialmicrobe_kraken2_filters_v2.tar.gz
snakemake genus_matrices --configfile config/config.yaml config/kraken2.study.example.yaml --cores 16 --dry-run
snakemake genus_matrices --configfile config/config.yaml config/kraken2.study.example.yaml --cores 16 --rerun-incomplete
```

| File | `references.kraken2` key | Used for |
|---|---|---|
| `animals_plantae_exclusions.tsv` | `exclusions` | The `taxid` column controls numeric exclusion. Nonempty `genus_name` entries also filter the named genus matrix by exact name, including homonyms. |
| `taxDB_data_rev.csv` | `taxonomy_names` | Taxon naming and species-to-genus rollup. The required columns are `taxID,higher_ID,name,rank`. |

The combined table preserves the taxid set from `animals_plantae_entries_new.txt` and the exact-name set from `animals_plantae_entries.txt`. For custom or v1 files, the base configuration still accepts `exclude_taxids` and `exclude_genus_names` when `exclusions` is omitted. The study preset clears those split settings when applied. [Input and filtering details](../INPUTS_AND_FILTERING.zh-CN.md)

## Run with your own configuration

Use `genus_matrices` to build genus counts without running SMAS. The Kraken2 and SMTa rules also emit their usual species-level outputs. Select `all` instead when you want the configured end-to-end targets, including SMAS when enabled and spatial coordinates are available.

```bash
snakemake genus_matrices --configfile config/config.yaml --cores 16 --dry-run
snakemake genus_matrices --configfile config/config.yaml --cores 16 --rerun-incomplete
```

See the [Snakemake configuration documentation](https://snakemake.readthedocs.io/en/stable/snakefiles/configuration.html) for configuration overrides.

## Outputs and methods

Output folders have the form `results/<sample_id>/<method>/`.

| Method | Files and counting unit |
|---|---|
| Kraken2 | `kraken2.tsv`, `kraken2_report.tsv`, `genus_counts.tsv`, `species_counts.tsv`, and corresponding taxid matrices. The BAM extractor uses the original CB/UB and homopolymer filter, followed by CHM13 subtraction. Read assignments at rank `S*` are counted at species level and rolled up to their ancestor genus for SMAS, as in the database's species-to-genus step. Named matrices require signal in at least two spots by default. |
| PathSeq | `pathseq.bam`, `output.pathseq.txt`, `genus_counts.tsv` and `visium.raw_matrix.genus.csv`. The original BAM provides the spot and UMI tags for PathSeq read-name matches. The highest mapping quality is used per spot and UMI, and ambiguous genus assignments are dropped. |
| SMTa | `unmapped.nonpolyB.blast.tsv`, `SMT_summary.txt`, `matrix.mdx` and named genus and species matrices. The branch uses the original BLAST thresholds, SMTa taxonomy lookup and species-majority voting per spot and UMI. Tied species votes are discarded. |
| SMAS | `smas_genus.csv` and `genus_smas_filtered.tsv`. The graph uses the six-neighbor query convention from the original script, which includes the query point before self-edges are discarded. Components require at least four spots. The score uses 300 seeded permutations by default and reports both all-tissue and positive-spot denominators. Scores are zeroed for genera with fewer than five positive spots. The filtered matrix retains genera above the configured threshold on `score_column`, which defaults to `SMAS_pos_raw`. |

The TSV matrices use taxa as rows and filtered barcode identifiers as columns. SMAS uses the in-tissue subset of those barcodes. Classifications with zero retained taxa produce header-only count matrices and score tables. Logs and benchmarks are saved per sample under `logs/` and `benchmarks/`.

The workflow ports `run_spmicrobe_kk2_new.rule.py`, `pathseq_pipeline/pathseq.rule.py` and its UMI annotator, `compare/resource_SMTa.py`, `filter_new/sp_to_genus.py`, and `filter_new/filter_SMAs_0901_genus.py`. For a standalone SMAS run on a compatible TSV matrix, see `python workflow/scripts/smas.py --help`.

See [the validation record](../VALIDATION.md) for the full-sample and bounded tests.

## Post-SMAS analysis methods

Choose analyses in the JSON `plots` array. Run them on the filtered matrix, or supply the original microbial matrix and matching score table to select rows with a SMAS score strictly greater than a new threshold. The latter route reuses the permutation results. Each section is processed independently, with spot metadata and expression aligned by barcode. Eligible spots are the matrix barcodes with in-tissue coordinates, or the supplied whitelist intersected with in-tissue coordinates. Whitelisted spots missing from the microbial matrix contribute zero counts. A microbial count of at least one defines detection.

| Module | Calculation and output |
|---|---|
| `qc` | Sum counts across all retained taxa per spot. Plot the microbial totals, optional host library counts and optional histology. Rank taxa by the number of positive spots, display the top 20 and export all retained taxa to TSV. |
| `spatial` | Map each selected microbial count or supplied host expression value to its spot coordinates. An optional image scale registers coordinates to the histology PNG. |
| `bubble` | Within each cluster, divide positive spots for the selected taxon by all eligible spots in that cluster. Bubble area represents the percentage. The table also reports both counts. |
| `heatmap` | Average each selected gene's supplied expression over spots in each cluster. Scale the displayed means to 0–1 per gene for colour. Retain unscaled means in the table; constant rows use colour value zero. |
| `track` | Call Scanpy's `sc.pl.tracksplot`, the renderer used by SpatialMicrobeDB. Group spots by cluster and scale each feature track separately. For TSV inputs, compute the cluster tree from the selected features using Pearson correlation distances and complete linkage when defined. Host genes are optional. |
| `corr` | Compute pairwise Spearman correlations of the selected features across eligible spots. Use a fixed −1 to +1 scale and mark undefined correlations for constant features in grey. |
| `association` | Evaluate two outcomes separately: detection across eligible spots and raw count among positive spots. Correlate the residual ranks of the target and outcome after adjusting for host depth rank. For a cell-type proportion, also adjust for cluster. For a cluster-membership target, use its binary indicator and adjust for depth alone. Exclude spots with zero host depth or missing target proportion; report the effective sample size and return NA for an undefined effect. |
| `regions` | Select two observed clusters. For each taxon and cluster, report the positive count, eligible count and detection percentage. |

### Reference-based cell-type deconvolution

Configure each section independently. Under `deconvolution`, provide `reference_counts` (genes × cells), `cell_labels` (TSV columns `barcode`, `cell_type`) and `spatial_counts` (genes × spots). Both matrices require raw integer host counts. Supply a 10x MEX directory with matrix, features and barcodes, or a TSV/CSV with gene IDs in the first column and barcodes in the header. Gzipped files are supported. MEX uses feature IDs from column one and retains Gene Expression rows. Use the same gene ID system and species in both matrices. Keep log-normalized values used for other plots in the separate `expression` field. [10x MEX format](https://www.10xgenomics.com/support/software/space-ranger/latest/analysis/outputs/space-ranger-feature-barcode-matrices)

The built-in model intersects genes by ID, excludes reference cells with zero shared-gene counts, and averages raw counts per gene within each annotated type. For each eligible spot it fits the shared-gene count vector to a nonnegative linear combination of these type profiles, then divides each coefficient by their sum. Keeping differences in average reference library size lets the coefficients approximate relative cell numbers when per-cell capture and RNA content transfer between reference and tissue. Platform differences, similar profiles and missing reference types can bias the estimates. The fractions sum to one across represented types. Exact rank deficiency stops the fit. [SciPy NNLS](https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.nnls.html)

The section output contains `cell_proportions.tsv` (one row per eligible barcode), `deconvolution_reference.tsv` (shared gene and reference cell counts), and `deconvolution_qc.tsv` (per-spot status). A missing spatial barcode, zero shared-gene counts or no fitted reference signal yields missing fractions. Select a type in `association.cell_column`; analysis 7 excludes missing fractions and uses `cluster` and `host_counts` from metadata. To reuse fractions, replace the entire `deconvolution` block with `cell_proportions` pointing to a TSV/CSV containing `barcode` and named fraction columns. Imported rows are matched by barcode, extra rows are ignored, and missing spots remain missing. A fraction column already in metadata needs neither section option. Cluster-membership mode works independently of these inputs. [Reference configuration](../examples/downstream/with-reference.json) · [Import configuration](../examples/downstream/import-fractions.json)

Each module writes a PDF, a 300 dpi PNG and the associated numerical table or tables. Text defaults to 14 pt and legends to 16 pt. Set `font_size` and `legend_font_size` in the configuration to change them independently. [Runnable example](../examples/downstream/plots.json) · [Input columns and settings in Chinese](post-smas.zh-CN.md)
