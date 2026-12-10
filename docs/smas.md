# Calculate SMAS from an existing matrix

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

The included [synthetic example](../examples/smas/README.md) retains `clustered` at the study default `SMAS_pos_raw > 0`.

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

Pass the retained counts to `plot_spatial.py --counts` to plot a section. [Plotting commands](plotting.md) · [Validation](../VALIDATION.md) · [中文输入与过滤指南](../INPUTS_AND_FILTERING.zh-CN.md)
