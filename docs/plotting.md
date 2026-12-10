# Plot a spatial section

The plotting CLI takes a microbial count matrix and spot coordinates. All inputs align by barcode. Each run writes PDF, 300 dpi PNG and numerical TSV files under the section name in a new output directory. You can run it independently of Snakemake.

## Run one plot

Run from the repository root. This example draws only the spatial map for *Fusobacterium* on GSM6339636.

```bash
conda env create -f environment.plots.yml
conda activate spatialmicrobe-plots
d=examples/oral-cancer

python plot_spatial.py --sample GSM6339636 \
  --counts "$d/microbes.tsv.gz" --coordinates "$d/coordinates.tsv.gz" \
  --plots spatial --microbes Fusobacterium --out results/fusobacterium_spatial
```

To draw only a host gene heatmap, use `--plots heatmap` and add cluster metadata and expression.

```bash
python plot_spatial.py --sample GSM6339636 \
  --counts "$d/microbes.tsv.gz" --coordinates "$d/coordinates.tsv.gz" \
  --metadata "$d/metadata.tsv.gz" --expression "$d/genes.tsv.gz" \
  --plots heatmap --genes COL1A1 KRT14 ACTA2 PTPRC --out results/host_heatmap
```

List several modules after `--plots` to run them together. See [the eight-module example and README figure command](../examples/oral-cancer/README.md).

## Choose a module

| `--plots` | What it shows | Additional inputs |
|---|---|---|
| `qc` | Total retained counts and taxon detection | Optional histology PNG and `host_counts` in metadata |
| `spatial` | One spatial map per selected feature | `--microbes`, or `--expression` with `--genes`. Optional `--image` and `--image-scale` |
| `bubble` | Microbial detection by cluster | `--microbes` and metadata with `cluster` |
| `heatmap` | Within-gene scaled cluster means | `--expression`, `--genes` and metadata with `cluster` |
| `track` | Per-spot tracks grouped by cluster | Metadata with `cluster`. Select microbes, genes or both |
| `corr` | Spot-wise Spearman correlations | Select microbes, genes or both |
| `association` | Adjusted association with a cell fraction or cluster | `--microbes`, metadata with `cluster` and `host_counts`, and either `--cell-column` or `--cluster` |
| `regions` | Detection in two clusters | `--microbes`, metadata with `cluster` and `--regions 0 1` using two labels present in the section |

## Use your data

- `--counts` accepts the raw counts retained by SMAS. Use taxa as rows and spot barcodes as columns. `--coordinates` needs `barcode,x,y` or the equivalent headered Space Ranger fields. `--whitelist` can restrict the analysis to the same barcodes used for scoring.
- `--metadata` has one row per spot and a `barcode` column. `--expression` contains genes as rows and barcodes as columns. Supply the gene values you want plotted, such as log-normalized expression, and select them with `--genes`.
- To change the SMAS cutoff while plotting, use the full scored count matrix with `--scores` and `--threshold`. Match `--sample` to the score table's `Sample_ID`.
- For layout options, run `python plot_spatial.py --help`. `--font-size` and `--legend-font-size` set text sizes and `--point-size` adjusts spatial points.

For multiple sections or cell-type deconvolution, use the [JSON examples](../examples/downstream/plots.json) and [configuration guide in Chinese](post-smas.zh-CN.md#批量运行与去卷积). See [analysis methods](plotting-methods.md) for normalization and statistical details.
