# SMAS 后的下游绘图

已有微生物计数矩阵和对应的 spot 坐标，就可以用 `plot_spatial.py` 出图。各表按 barcode 对齐，每次导出 PDF、300 dpi PNG 和结果 TSV。

## 从已有结果开始

在仓库根目录运行下面的命令，只绘制公开示例 GSM6339636 的 Fusobacterium 空间图。

```bash
conda env create -f environment.plots.yml
conda activate spatialmicrobe-plots
d=examples/oral-cancer

python plot_spatial.py --sample GSM6339636 \
  --counts "$d/microbes.tsv.gz" --coordinates "$d/coordinates.tsv.gz" \
  --plots spatial --microbes Fusobacterium --out results/fusobacterium_spatial
```

换成自己的数据时，`--counts` 填 SMAS 筛选后保留的原始非负计数（微生物 × spot），`--coordinates` 至少含 `barcode,x,y`，也支持带表头的 Space Ranger 坐标。使用白名单评分时，可通过 `--whitelist` 复用同一份 spot 清单。输出请选择一个新目录。

## 选择模块

`--plots` 后写一个模块即可单独出图，也可以并列写多个。以下是在计数矩阵和坐标之外需要补充的输入。

| 模块 | 补充输入 |
|---|---|
| `qc` 组织与计数质控 | 可选组织 PNG 或 `host_counts` |
| `spatial` 空间图 | `--microbes`，或 `--expression` 加 `--genes`。可选 `--image`、`--image-scale` |
| `bubble` 检出气泡图 | `--microbes` 和含 `cluster` 的 `--metadata` |
| `heatmap` 表达热图 | 含 `cluster` 的 `--metadata`、`--expression` 和 `--genes` |
| `track` TrackPlot | 含 `cluster` 的 `--metadata`。可选微生物、基因或两者 |
| `corr` 相关图 | 选择微生物、基因或两者 |
| `association` 关联分析 | `--microbes` 和含 `cluster,host_counts` 的 `--metadata`，再选 `--cell-column` 或 `--cluster` |
| `regions` 两组比较 | `--microbes`、含 `cluster` 的 `--metadata` 和两个有效组标签，如 `--regions 0 1` |

metadata 每行一个 spot，必须有 `barcode` 列。基因表达表为基因 × spot，使用希望展示的表达量。字号用 `--font-size` 和 `--legend-font-size` 调整，空间点用 `--point-size` 调整。[单独绘制基因热图](plotting.md#run-one-plot) · [八项分析及拼图命令](../examples/oral-cancer/README.md)

## 批量运行与去卷积

多切片可以在一个 JSON 中配置，每个切片的输入路径相对 JSON 所在目录。先运行 [SMAS 示例](smas.md) 生成示例矩阵，再运行以下命令。

```bash
Rscript workflow/scripts/downstream.R examples/downstream/plots.json results/downstream
```

- **调整 SMAS 阈值**。传入评分所用的完整矩阵及评分表，再指定 `threshold`，可复用置换结果。命令行可用 `--scores` 和 `--threshold`，切片名须与分数表的 `Sample_ID` 一致。
- **使用细胞比例**。比例若已在 metadata 中，用 `--cell-column` 选列即可。也可在 JSON 中导入 `cell_proportions` 表，或提供原始计数与细胞类型标签估计比例。[导入示例](../examples/downstream/import-fractions.json) · [从参考数据估计的示例](../examples/downstream/with-reference.json) · [计算方法与字段](plotting-methods.md#reference-based-cell-type-deconvolution)
