# SpatialMicrobe

SpatialMicrobe identifies microbial taxa in spatial transcriptomics data, builds spot-level count matrices and scores the spatial aggregation of microbial signals with SMAS.

## Microbial identification

Start with Space Ranger or compatible Cell Ranger outputs. The Snakemake workflow supports Kraken2, PathSeq and SMTa. The Kraken2 branch performs a second host alignment against T2T-CHM13. [Inputs, references and run commands](docs/full-workflow.md) · [PathSeq and SMTa small-BAM example](docs/full-workflow.md#pathseq-and-smta-on-a-small-bam)

## Calculate SMAS from an existing matrix

Supply a microbial count matrix and matching spot coordinates. SMAS combines the coverage of connected positive spots with a permutation score and outputs scores and a filtered count matrix. The study used the strict cutoff `SMAS_pos_raw > 0`. [Standalone SMAS quick start](docs/smas.md)

## Optional downstream analysis and visualization

Use `plot_spatial.py --plots` to select one or more modules. The CLI saves figures as PDF and PNG and exports the values as TSV. [Single-plot commands and inputs](docs/plotting.md) · [Eight-module oral cancer example](examples/oral-cancer/README.md) · [View the example figure](docs/figures/oral-cancer.png)

## SpatialMicrobeDB

Browse public tissue sections, explore microbial distributions and host gene expression, and download available data. [Open SpatialMicrobeDB](https://www.biomedical-web.com/spatialmicrobedb/)

[中文输入与过滤指南](INPUTS_AND_FILTERING.zh-CN.md) · [中文绘图指南](docs/post-smas.zh-CN.md) · [Validation results](VALIDATION.md)
