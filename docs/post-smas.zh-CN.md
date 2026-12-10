# SMAS 后的可选下游分析

单张切片可以直接在命令行指定输入、图型和参数。每张图导出 PDF、300 dpi PNG 和用于复核数值的 TSV。所有输入按 barcode 对齐。

```bash
conda env create -f environment.plots.yml
conda activate spatialmicrobe-plots
python plot_spatial.py --counts my_counts.tsv --coordinates my_spots.tsv \
  --plots qc spatial --microbes Fusobacterium --out results/my_section
```

例如要增加按 cluster 统计的检出气泡图，可在 `--plots` 后加入 `bubble`，并用 `--metadata` 提供含 `barcode` 和 `cluster` 的表。基因图通过 `--expression` 和 `--genes` 指定；图例字号可用 `--legend-font-size` 调整。[真实口腔癌示例及全部命令](../examples/oral-cancer/README.md)

下文的 JSON 入口适合多切片批处理、从单细胞参考估计比例或复用已有配置。`plots` 数组决定生成哪些图。JSON 教学示例使用 36 个合成 bin。

## 从已有结果开始

先完成 [SMAS 示例](smas.md)，生成 `results/smas/filtered_counts.tsv`。在仓库根目录执行：

```bash
conda env create -f environment.plots.yml
conda run -n spatialmicrobe-plots Rscript workflow/scripts/downstream.R examples/downstream/plots.json results/downstream
```

第二个参数是新的输出目录，其父目录须存在。配置内的输入路径相对 **JSON 所在目录** 解析。独立的绘图环境包含 R、jsonlite、png 以及第 5 项使用的 Python / Scanpy。已有绘图环境可用 conda env update -f environment.plots.yml 更新。

**已选阈值**：将 `sections.<切片>.counts` 指向 SMAS 输出的 filtered_counts.tsv。QC 汇总全部保留行，`microbes` 只选择需要单独展示的分类。输入零表示这个 spot 的计数为零。selected_taxa.tsv 记录请求的每个菌是否保留。

**尝试另一个阈值**：将 counts 指向过滤前的完整计数矩阵，给该切片增加 `"scores": "../../results/smas/scores.csv"`，在 JSON 顶层增加 `"score_column": "SMAS_pos_raw", "threshold": 0.25`。脚本按 **score > threshold** 选择，不重新计算置换。切片名应与 scores.csv 的 Sample_ID 一致。各切片若采用不同阈值，可分别提供各自已过滤的矩阵。

## 选择模块

| 图号 | plots 值 | 结果及解释 |
|---|---|---|
| 1 | qc | 可选组织原图，宿主总计数（如有）和保留菌总计数空间图。水平条按阳性 spot 数排序，显示前 20，TSV 含全部保留分类。|
| 2 | spatial | 每个指定微生物或基因单独出图。阳性微生物用黑紫至亮黄色阶，宿主表达用橙色。两者都可叠加同一张切片 PNG。|
| 3 | bubble | 横轴为 cluster，纵轴为菌。点面积对应该 cluster 内的阳性 spot 比例。输出分子、分母和百分比。|
| 4 | heatmap | 按 cluster 计算基因平均表达，再按基因将展示的均值缩放到 0–1，使用暖棕色阶。常数行显示为 0。原始均值另存 TSV。|
| 5 | track | 同一 cluster 的 spot 连排，彩色轨迹显示每个特征在各 spot 的数值，每条轨迹单独定标。直接使用网页的 scanpy.pl.tracksplot，按 seurat_clusters 分组。用户 TSV 没有网站的预计算树，按所选特征计算 cluster 均值的 Pearson 相关距离并完全连接聚类。只有一个 cluster、单一特征或相关距离不可定义时，保留轨迹并省略树。|
| 6 | corr | 所选微生物与可选宿主基因之间的 spot 水平 Spearman 相关；固定 -1 到 +1 蓝白红色阶，常数特征的未定义值标灰。|
| 7 | association | 在同一坐标上展示细胞比例或 cluster 成员身份及指定菌计数，同时分别估计与微生物检出、阳性 spot 内计数的调整后秩相关。导出每个效应的有效 n、rho 和 spot 明细。|
| 8 | regions | `"regions":["0","1"]` 指定两个已有 cluster，比较两组阳性率。TSV 给出各组阳性数和有效 spot 数。|

**只画微生物空间图**：将 plots 改为 `["spatial"]`，microbes 填入保留的分类名，删除 genes。只用微生物也能运行 track 和 corr。仅运行 qc 时无需聚类标签、宿主矩阵或去卷积结果。

## 自有数据

### 是否需要先做细胞去卷积？

第 7 项支持两条路径。两者都在顶层设置 `"association":{"cell_column":"Fibroblast"}` 选择目标细胞类型，并为每个有效 spot 在 `metadata` 中提供 `cluster` 和 `host_counts`。

**有单细胞参考时直接计算。** 在对应的 `sections.<切片名>` 中增加以下配置。路径相对 JSON 所在目录。

```json
"deconvolution": {
  "reference_counts": "reference_counts.tsv",
  "cell_labels": "cell_labels.tsv",
  "spatial_counts": "spatial_host_counts.tsv"
}
```

两份矩阵均使用宿主原始整数计数，一份为基因 × 单细胞，一份为基因 × spot。支持 TSV、CSV（首列基因 ID，其余列名为 barcode）或 10x MEX 目录，支持 gzip。10x 目录读取 features 第一列的基因 ID，只使用 Gene Expression 行。两侧应使用同物种、同一命名体系的唯一基因 ID。标签 TSV 至少含 `barcode`、`cell_type` 两列。用于其他图的 log-normalized 表达量仍填在 `expression`。

程序以两份矩阵的共有基因计算各细胞类型的平均原始计数谱，对每个 spot 做非负最小二乘拟合（NNLS），再将系数归一化为总和为 1 的比例。估计代表参考涵盖的细胞类型；遗漏的细胞类型、相似的表达谱或参考与组织的捕获效率差异都会影响结果。每张切片导出 `cell_proportions.tsv`、逐 spot 的 `deconvolution_qc.tsv` 和参考细胞数及共有基因数表 `deconvolution_reference.tsv`。匹配不到宿主 barcode、共有基因计数为零或无可拟合信号的 spot，其比例记为 NA，第 7 项自动排除。

**已经有去卷积结果时直接导入。** 将上述整段换为 `"cell_proportions":"fractions.tsv"`。表中每行一个 spot，含 `barcode` 和一个或多个细胞类型列，如 `Fibroblast`。填 0–1 比例（0.32 表示 32%），未知值填 NA。程序按 barcode 自动对齐。若比例已在 `metadata` 里，只设置目标列即可。

完成 SMAS 示例后，在仓库根目录执行第一行，即可从参考数据直接运行第 7 项及其他示例图；第二行演示复用第一行导出的比例，仅重跑第 7 项。

```bash
conda run -n spatialmicrobe-plots Rscript workflow/scripts/downstream.R examples/downstream/with-reference.json results/with-reference
conda run -n spatialmicrobe-plots Rscript workflow/scripts/downstream.R examples/downstream/import-fractions.json results/import-fractions
```

如果研究问题是“属于某个 cluster 的 spot 是否更常检出该菌”，可用 `"association":{"cluster":"3"}`，仅需已有的 cluster 标签和宿主深度。结果解释为该 cluster 成员身份与微生物的关联。其余七个模块均无需细胞去卷积。

| 每张切片的字段 | 格式及作用 |
|---|---|
| counts | TSV / CSV，第一列是唯一微生物名，后面每列一个 barcode，值为原始非负计数。对转置输入运行过 SMAS 的用户可直接使用它输出的特征 × spot 矩阵。|
| coordinates | 含 barcode、x、y，或 Space Ranger 的 pxl_col_in_fullres、pxl_row_in_fullres。可有 0/1 的 in_tissue。|
| whitelist | 可选，一行一个 barcode。若 SMAS 使用白名单，这里传同一份。无白名单时用矩阵列中的组织内 spot。有白名单时取白名单和组织内坐标的交集，原始矩阵中缺失的白名单 spot 按零计，与仓库 SMAS 的处理一致。|
| metadata | 含 barcode，每个有效 spot 一行。cluster 列用于 3–5、7、8；host_counts 可填宿主总 UMI、reads 或用户已定义的宿主计数，用于 QC 和第 7 项深度校正。细胞比例另设命名列。|
| expression | 已准备的宿主表达表，基因 × spot，与 counts 同格式，可仅提供感兴趣基因。图 2、4–6 按输入值绘制；例如可传已经 log-normalized 的表达量。|
| image / image_scale | 可选 PNG。坐标原点在左上，x 向右、y 向下。像素坐标乘 image_scale 后叠在 PNG 上。使用 10x hires 图和 fullres 坐标时，传 scalefactors_json.json 中的 tissue_hires_scalef。默认 1。|

坐标、metadata 与表达矩阵按 barcode 精确连接，不依赖初始行列顺序。各比较的分母为该切片所选的有效组织 spot；可用白名单复现特定数据集的 QC 范围。阳性定义为原始计数 ≥1。字号按 pt 计，`font_size` 和 `legend_font_size` 分别默认为 14 和 16，可单独调节。配置 `point_size` 可调整空间点的大小。矩阵以稠密表载入，超大切片可先导出所需宿主基因，再运行绘图。

**细胞比例模式**用 `"association":{"cell_column":"Fibroblast"}`。该列可由内置去卷积生成，也可直接导入。缺失值及宿主深度为零的 spot 排除。对细胞比例和微生物指标分别排秩，再去除宿主深度秩和 cluster 固定效应，最后相关两个残差。**Cluster 模式**用 `"association":{"cluster":"3"}`，对“属于 cluster 3”这一 0/1 变量与微生物指标做深度校正。它按成员身份定义比较，因此不再对同一组 cluster 哑变量校正。正计数关联仅在阳性 spot 内计算；无变异或剩余自由度不足时给 NA。结果描述同一位置上的关联，没有做空间邻域置换或因果推断。
