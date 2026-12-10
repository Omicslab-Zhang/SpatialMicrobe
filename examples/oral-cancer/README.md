# Oral squamous cell carcinoma · GSM6339636

From the repository root, activate the environment defined in `environment.plots.yml`. Run the command below to generate all eight plots, then assemble the README figure from their output tables.

```bash
d=examples/oral-cancer
python plot_spatial.py --sample GSM6339636 \
  --counts "$d/microbes.tsv.gz" --coordinates "$d/coordinates.tsv.gz" \
  --metadata "$d/metadata.tsv.gz" --expression "$d/genes.tsv.gz" \
  --image "$d/histology.png" --image-scale 0.5 \
  --plots qc spatial bubble heatmap track corr association regions \
  --microbes Fusobacterium Parvimonas Campylobacter Prevotella Selenomonas Leptotrichia \
  --genes COL1A1 KRT14 KRT13 KRT5 ACTA2 PTPRC \
  --cell-column Fibroblast --regions 0 1 --out results/oral-gallery

python "$d/draw_figure.py" results/oral-gallery/GSM6339636 results/oral-gallery.png
```

The 63 taxa have nonzero post-SMAS counts on this section. Of the 2,147 database-eligible spots (matched microbial barcodes with usable host data), 1,783 detect at least one retained taxon and 860 detect *Fusobacterium*. The spatial table uses the released viewer coordinates; the bundled histology image is reduced to half the viewer resolution along each axis. The gene table contains released viewer expression values. All tables are joined by spot barcode.

The fibroblast column comes from the database's SPOTlight analysis using the oral cancer single-cell reference GSE215403. Both fitting methods were compared on identical inputs in this section. The optional built-in NNLS estimated zero fibroblast fraction for 99.0% of spots; agreement with SPOTlight was low (spot-wise Spearman ρ = 0.063). The figure uses the imported SPOTlight estimates. Its adjusted correlations with *Fusobacterium* are +0.116 for detection and +0.052 for counts in positive spots.

For the compact plate, cluster summaries display the eight largest eligible clusters. The track panel displays six individually scaled features in numeric cluster order, with labels on groups of at least 55 spots. The individual Scanpy TrackPlot includes all selected features and its cluster dendrogram. The correlation panel displays four microbes and four genes. All clusters and selected features remain available in the individual outputs.

[SpatialMicrobeDB section](https://www.biomedical-web.com/spatialmicrobedb/visualization?datasetID=SPMDBD00000020&sampleID=SPMDBS00000136) · [Spatial study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE208253) · [Single-cell reference](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE215403)
