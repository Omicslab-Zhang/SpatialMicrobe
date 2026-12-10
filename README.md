# SpatialMicrobe

SpatialMicrobe scores spatial aggregation of microbes with SMAS and visualizes retained taxa alongside host gene expression on a tissue section.

## Plot your own section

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

## Oral cancer example

GSM6339636 contains 63 retained microbial taxa across 2,147 eligible spots. The example pairs *Fusobacterium* with host gene *COL1A1* and uses the database's published SPOTlight fibroblast proportions for association. The input tables, tissue image and commands are included. [Reproduce this figure](examples/oral-cancer/README.md)

[![SpatialMicrobe analysis of oral squamous cell carcinoma showing tissue QC, spatial maps, cluster summaries, feature tracks, correlations and regional detection.](docs/figures/oral-cancer.png)](docs/figures/oral-cancer.png)

## Calculate SMAS from an existing matrix

With unfiltered microbial counts, run the standalone SMAS script first. It writes a score table and the count matrix retained at your cutoff. Pass that matrix to `plot_spatial.py --counts`. [SMAS command, input formats and cutoff](docs/smas.md) · [中文输入指南](INPUTS_AND_FILTERING.zh-CN.md)

## Generate a microbial genus matrix

For aligned Space Ranger or Cell Ranger data, the upstream Snakemake workflow generates genus counts with Kraken2, PathSeq or SMTa. [Upstream setup and commands](docs/full-workflow.md) · [Validation](VALIDATION.md)
