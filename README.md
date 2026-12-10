# SpatialMicrobe

SpatialMicrobe uses the **Spatial Microbial Aggregation Score (SMAS)** to filter microbial count matrices from spatial transcriptomics. SMAS combines the extent of connected groups of positive locations with a permutation score that holds the number of positive locations fixed. It scores each microbial feature and retains rows above a user-selected cutoff.

| What you have | Where to start |
|---|---|
| Space Ranger or compatible Cell Ranger outputs | [1. Generate a microbial genus matrix](#generate-a-microbial-genus-matrix) |
| A microbial count matrix and matching spot or bin coordinates | [2. Calculate SMAS and filter the matrix](#calculate-smas-from-an-existing-matrix) |
| SMAS scores or filtered counts | [3. Choose downstream plots](#choose-downstream-plots-after-smas) · [Methods](docs/full-workflow.md#post-smas-analysis-methods) · [中文指南](docs/post-smas.zh-CN.md) |

![Workflow from microbial counts and SMAS to eight analyses. For analysis 7, estimate cell fractions from an annotated single-cell reference and spatial host counts, or import an existing fraction table.](docs/figures/spatialmicrobe-workflow.svg)

Start at the stage that matches your inputs. For downstream analysis, supply host expression, cluster labels or cell-type estimates as required by the plots you select.

## Generate a microbial genus matrix

Start with the aligned BAM and filtered barcode list from Space Ranger or a compatible `cellranger count` run. The workflow uses the corrected `CB` and `UB` tags on eligible reads. Matrix columns are spots for Space Ranger or cell barcodes for ordinary Cell Ranger data. Coordinates are optional for this route. [Space Ranger outputs](https://www.10xgenomics.com/support/software/space-ranger/latest/tutorials/outputs/output-overview) · [Cell Ranger BAM tags](https://www.10xgenomics.com/support/software/cell-ranger/latest/analysis/outputs/cr-outputs-bam)

Set up the [Snakemake environment, sample manifest and classifier databases](docs/full-workflow.md). Then run the `genus_matrices` target. The output for each selected method is `results/<sample_id>/<method>/genus_counts.tsv`.

```bash
snakemake genus_matrices --configfile config/config.yaml --cores 16 --rerun-incomplete
```

For the study's Kraken2 filters, extract the downloaded archive from the repository root. The preset uses `animals_plantae_exclusions.tsv` for both taxid and historical genus-name exclusions, and `taxDB_data_rev.csv` for taxonomy. [Download the filter archive](https://github.com/Omicslab-Zhang/SpatialMicrobe/releases/download/filters-v2/spatialmicrobe_kraken2_filters_v2.tar.gz)

```bash
tar -xzf spatialmicrobe_kraken2_filters_v2.tar.gz
snakemake genus_matrices \
  --configfile config/config.yaml config/kraken2.study.example.yaml \
  --cores 16 --rerun-incomplete
```

## Calculate SMAS from an existing matrix

Run these commands from the repository root. The SMAS environment needs Python, NumPy, pandas, scikit-learn and NetworkX. This route uses the count matrix and coordinates directly.

```bash
conda env create -f environment.smas.yml
conda activate spatialmicrobe-smas
mkdir -p results/smas

python workflow/scripts/smas.py \
  examples/smas/microbe_counts.tsv examples/smas/coordinates.csv \
  results/smas/scores.csv results/smas/filtered_counts.tsv \
  --sample-id demo --seed 42 --permutations 300 \
  --score-column SMAS_pos_raw --threshold 0
```

The included [synthetic example](examples/smas/README.md) retains `clustered` at the study default `SMAS_pos_raw > 0`.

### Prepare your own input

| Input | Format |
|---|---|
| Microbial count matrix | A `.tsv` or `.csv` with feature IDs in the first column and one column per spatial spot or bin. Use raw nonnegative counts and unique IDs. For a spot-by-feature table, add `--transpose`. |
| Coordinates | A `.csv` or `.tsv` with `barcode`, `x` and `y` in the same spatial unit. `barcode` is the spot or bin ID and must match the matrix. Optional `in_tissue` values of `0` and `1` mark background and tissue. Headered Space Ranger coordinates with `pxl_row_in_fullres` and `pxl_col_in_fullres` also work. |
| Optional barcode whitelist | Insert a one-ID-per-line file after the coordinate table and before the output paths. It sets the eligible locations and their order. The scoring code treats eligible locations absent from the matrix as zero. |

Use one section and one spatial resolution per run. When a sparse export omits all-zero tissue spots or bins, retain their IDs as zero columns or pass a complete tissue whitelist. Those locations define the permutation background. Matrix columns define that background when you omit the whitelist. The filtered TSV preserves the input count values and spatial columns, including background columns if you supplied them.

`scores.csv` contains the score for every input feature, the positive-location count, the number of valid components and the component and permutation statistics. `filtered_counts.tsv` keeps the features whose selected SMAS value is **strictly greater** than `--threshold`. Use the score table to inspect the cutoff you choose for your dataset.

### How SMAS scores spatial aggregation

1. Build a spatial graph on eligible in-tissue locations. The study's nearest-neighbor query returns up to six locations including the query location, and the graph discards self-loops.
2. Mark locations with a microbial count of at least one as positive. Count positive locations in connected components of at least four locations. The score table reports fractions relative to all eligible locations and relative to positive locations.
3. Randomly place the same number of positive locations on that graph and compare the component coverage with the observed coverage. The default uses 300 permutations and seed 42. SMAS averages the component fraction and the permutation score. Features with fewer than five positive locations have a zero SMAS score.

The study default `SMAS_pos_raw` uses the untransformed fraction with positive locations as its denominator. Its strict `> 0` cutoff reproduces the study setting. SMAS measures spatial aggregation in the supplied matrix.

See [validation](VALIDATION.md) and [the Chinese input and filtering guide](INPUTS_AND_FILTERING.zh-CN.md) for additional details.

## Choose downstream plots after SMAS

Use any subset of the eight downstream analyses. The synthetic example starts with the filtered matrix from the SMAS quick start above.

![Eight downstream outputs for the 36-bin synthetic example, including the Scanpy TrackPlot and cell-type association.](docs/figures/post-smas-example.png)

The example uses synthetic data for 36 bins. Panel 7 shows fibroblast fractions estimated from the single-cell reference alongside microbial counts. [Calculation methods and denominators](docs/full-workflow.md#post-smas-analysis-methods)

```bash
conda env create -f environment.plots.yml
conda run -n spatialmicrobe-plots Rscript workflow/scripts/downstream.R examples/downstream/plots.json results/downstream
```

Edit `plots` in the [example configuration](examples/downstream/plots.json) to select tissue QC and detection bars, spatial feature maps, cluster detection bubbles, gene expression heatmaps, Scanpy cluster-ordered tracks (the SpatialMicrobeDB web renderer), Spearman correlation, cell-type or cluster association, or two-region comparison. Each plot produces a PDF and a 300 dpi PNG alongside numerical TSVs. Gene expression, histology and cell proportions are optional inputs for the relevant modules. Body text defaults to 14 pt and legends to 16 pt. Set `font_size` and `legend_font_size` to adjust them independently. Paths inside the JSON are relative to that file. To reselect a cutoff without repeating permutations, supply the full count matrix, the matching SMAS scores and a numeric threshold. [Inputs, denominators and worked configuration (中文)](docs/post-smas.zh-CN.md)

### Optional cell-type deconvolution

After the SMAS quick start, choose how to supply spot fractions to analysis 7. Keep `cluster` and `host_counts` in the spot metadata for the adjusted association.

| What you have | What to configure |
|---|---|
| Annotated single cells and spatial host counts | Set the section's `deconvolution` paths to raw reference counts, cell labels and raw spatial host counts. Set `association.cell_column` to the desired reference label. The run estimates and saves fractions for all reference types, then analyzes the selected type. [Runnable reference example](examples/downstream/with-reference.json) |
| Previously estimated fractions | Set the section's `cell_proportions` to a table with a `barcode` column and one or more named 0–1 fraction columns. Select a column with `association.cell_column`. Fractions already present in metadata work directly. [Runnable import example](examples/downstream/import-fractions.json) |
| Cluster labels only | Set `association.cluster` to an observed label and omit fraction inputs. |

```bash
# Estimate fractions and run the plots, including analysis 7
conda run -n spatialmicrobe-plots Rscript workflow/scripts/downstream.R examples/downstream/with-reference.json results/with-reference
# Reuse the exported fractions and run only analysis 7
conda run -n spatialmicrobe-plots Rscript workflow/scripts/downstream.R examples/downstream/import-fractions.json results/import-fractions
```

The built-in method fits mean single-cell count profiles with nonnegative least squares (NNLS). It estimates relative fractions among the supplied cell types. [Input formats, assumptions and QC](docs/full-workflow.md#reference-based-cell-type-deconvolution) · [中文用法](docs/post-smas.zh-CN.md#是否需要先做细胞去卷积)

## Figure source

The workflow graphic is editable SVG. Its [Matplotlib source](docs/figures/draw_workflow.py) records the illustrative spot patterns and layout. Figure design followed the Scientific Visualization guidance in [Kassis et al., Scientific Agent Skills (2026)](https://arxiv.org/abs/2609.00065).

To rebuild the eight-panel example after the reference example, run `Rscript docs/figures/draw_post_smas_example.R results/with-reference/demo docs/figures/post-smas-example.png` in the plotting environment.
