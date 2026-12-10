# SpatialMicrobe

SpatialMicrobe identifies microbial taxa from spatial transcriptomics sequencing data and builds microbial count matrices for tissue sections. Its spatial microbial aggregation score (SMAS) helps prioritize taxa whose positive spots are spatially clustered. Optional downstream tools display the retained taxa alongside host gene expression and spot annotations.

## Microbial identification

The Snakemake workflow starts from aligned Space Ranger or compatible Cell Ranger outputs. It extracts candidate non-host reads and classifies microbial reads using Kraken2, GATK PathSeq or SMTa. The study’s Kraken2 workflow includes a second host alignment against the T2T-CHM13 assembly. Spot barcodes link taxonomic assignments to tissue locations. The workflow writes genus-level count matrices and, for supported methods, species-level matrices.

After configuring the sample sheet and reference paths, run `snakemake genus_matrices --configfile config/config.yaml --cores 16` from the repository root.

[Set up and run microbial identification](docs/full-workflow.md) · [Check workflow outputs](VALIDATION.md)

## Calculate SMAS from an existing matrix

SMAS combines a connected-component measure of the positive spots with a permutation-based score for spatial aggregation. The permutation step redistributes the same number of positive spots over eligible tissue locations. The study used the strict cutoff `SMAS_pos_raw > 0`.

Run SMAS as part of the workflow or directly on a microbial count matrix and matching spot coordinates. It writes a per-taxon score table and a filtered count matrix that can be passed to the plotting tools.

[Run standalone SMAS](docs/smas.md) · [中文输入与过滤指南](INPUTS_AND_FILTERING.zh-CN.md)

## Optional downstream analysis and visualization

Start with a microbial count table (taxa × spots) and a coordinate table with `barcode`, `x` and `y`. Use raw counts for the taxa you want to display. Choose one or more plots on the command line. Run from the repository root.

```bash
conda env create -f environment.plots.yml
conda activate spatialmicrobe-plots

python plot_spatial.py --counts my_counts.tsv --coordinates my_spots.tsv \
  --plots qc spatial --microbes Fusobacterium --out results/my_section
```

| Plot | Additional inputs and selections |
|---|---|
| `qc`, `spatial` | Optional histology PNG with `--image`. Select taxa with `--microbes`, or host genes with `--expression` and `--genes`. |
| `bubble`, `heatmap`, `track` | Supply cluster labels in `--metadata`. Select microbes for detection bubbles, genes for expression heatmaps, or either for cluster-ordered tracks. |
| `corr` | Select microbes, genes or both for a spot-wise Spearman correlation matrix. |
| `association`, `regions` | Supply spot metadata. Use `--cell-column Fibroblast` or `--cluster 3` for association, with host depth in `host_counts`. Use `--regions 0 1` to compare microbial detection in two clusters. |

Plots are saved as PDF and PNG with their source values as TSV. To adjust point size, fonts or the histology scale, see `python plot_spatial.py --help`. For multiple sections or optional reference-based deconvolution, use the [configuration guide](docs/post-smas.zh-CN.md) and [methods](docs/full-workflow.md#post-smas-analysis-methods).

### Oral cancer example

GSM6339636 contains 63 retained microbial taxa across 2,147 eligible spots. The example pairs *Fusobacterium* with host gene *COL1A1* and uses the database's published SPOTlight fibroblast proportions for association. The input tables, tissue image and commands are included. [Reproduce this figure](examples/oral-cancer/README.md)

[![SpatialMicrobe analysis of oral squamous cell carcinoma showing tissue QC, spatial maps, cluster summaries, feature tracks, correlations and regional detection.](docs/figures/oral-cancer.png)](docs/figures/oral-cancer.png)

## SpatialMicrobeDB

Browse public tissue sections, explore microbial distributions and host gene expression, and download available data. [Open SpatialMicrobeDB](https://www.biomedical-web.com/spatialmicrobedb/)
