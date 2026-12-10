# SpatialMicrobe 输入、参数和过滤文件

从 Space Ranger 或兼容的 Cell Ranger 输出生成微生物属矩阵时，请参阅[流程一](README.md#generate-a-microbial-genus-matrix)。已有微生物 × spot 或 bin 计数矩阵和对应的空间坐标时，使用[流程二计算 SMAS 并过滤矩阵](README.md#calculate-smas-from-an-existing-matrix)。

## 输入文件

工作流入口为 `Snakefile`。使用 `genus_matrices` 目标可直接生成属矩阵，只需要 BAM 和过滤后的 barcode。配置中的 `samples` 指向制表符分隔的样本表，`sample_id` 和 `outs_dir` 为必填列。`outs_dir` 可指向 Space Ranger 或兼容的 `cellranger count` 输出。普通 Cell Ranger 数据的矩阵列是细胞 barcode。可选列 `bam`、`barcodes`、`positions` 可覆盖对应文件路径。只有运行 SMAS 时才需要空间坐标。

| 文件 | 用途与要求 |
|---|---|
| `possorted_genome_bam.bam` | 默认 BAM。候选 reads 的 `CB` 和 `UB` 用于关联 spot 和 UMI。Kraken2 和 SMTa 的提取口径沿用经典 Visium 的 `-1` barcode 后缀。 |
| `filtered_feature_bc_matrix/barcodes.tsv.gz` | 定义输出 spot 白名单和列顺序。也支持未压缩的 `barcodes.tsv`，或从 `filtered_feature_bc_matrix.h5` 读取 `matrix/barcodes`。 |
| `spatial/tissue_positions.csv` | 提供 `in_tissue` 和全分辨率像素坐标。也支持旧版无表头的 `spatial/tissue_positions_list.csv`。 |

从上述输出开始时，可直接运行微生物流程。样本组织图像和宿主表达矩阵的计数值无需读取。SMAS 使用白名单和 `in_tissue == 1` 的交集，按全分辨率行、列坐标建图。

## 流程与参数

`methods` 可选 `kraken2`、`pathseq` 和 `smta`，支持同时启用多个。示例配置启用 Kraken2 和 SMAS。`threads`、`memory_mb` 用于调度资源，`executables` 可指定已有环境中的工具路径，`output_dir` 控制输出根目录。分类参考通过 `references` 提供。

| 流程 | 参考输入 | 分析设置和产物 |
|---|---|---|
| Kraken2 | `references.kraken2.db` 为含 `hash.k2d`、`opts.k2d`、`taxo.k2d` 的目录，正式样本测试使用 PlusPF。`host_bowtie2_prefix` 为 CHM13 Bowtie2 索引前缀。 | 从原 BAM 提取未定位且带有有效 `CB`、`UB` 的 reads，过滤同一 A/C/G/T/N 连续至少 7 碱基的序列，再经 Bowtie2 去除比对到 CHM13 的 reads。Kraken2 默认 `confidence: 0.05`、`memory_mapping: false`。汇总保留标为 `S`、`S1` 等物种层级的已分类 reads，再从这些 reads 汇总至祖先属。物种和属命名矩阵默认分别要求至少 2 个阳性 spot。物种在过滤 barcode 后判断，属在汇总后、输出白名单对齐前判断。输出原始分类、报告、taxid 和命名计数矩阵，计数单位为 reads。 |
| PathSeq | `references.pathseq` 提供宿主 BWA image、宿主 k-mer 文件、微生物 BWA image、微生物字典和分类数据库。 | 使用 GATK `PathSeqPipelineSpark`。默认裁剪后最短长度 60 bp、Java heap 48 GB，最小评分比对一致性固定为 0.7。按原流程设定 `is-host-aligned=false` 和 `filter-duplicates=false`。按 read 名与原 BAM 中未比对、带 `CB` 和 `UB` 的 reads 关联，每个 spot 和 UMI 取最高 mapping quality 的记录，保留能确定唯一属标签的 UMI。输出 PathSeq BAM、打分表与属 UMI 矩阵。 |
| SMTa | `references.smta.blast_db` 为 BLAST nucleotide 数据库前缀，`src` 为 SMTa 的 `src/` 路径。需要 `querytaxa.py` 和 `taxid2higherTaxid.tsv`、`taxid2taxclass.tsv`、`taxid2taxname.tsv`。 | 使用相同的 CB/UB 与同聚物候选 reads 提取。BLAST query coverage 和 percent identity 固定为 80%，每条 query 保留一个 target 和一个 HSP。按 SMTa 谱系规则筛选，保留细菌、古菌、病毒、真菌和符合原规则的其他真核命中。每个 spot 和 UMI 按物种支持 reads 投票，并列第一剔除。输出 BLAST 表、汇总和物种/属 UMI 矩阵。 |
| SMAS | 使用所选方法的属矩阵、过滤 barcode 和组织坐标，也可独立输入已有属矩阵。 | 默认 300 次随机置换，种子 42。邻居查询最多取 6 项（包含自身），去掉自环后构造无向图，要求阳性连通簇至少 4 个点。阳性定义为计数至少 1，少于 5 个阳性 spot 的属的 LCF 和置换分数归零。输出两种分母的 SMAS 和筛选矩阵。 |

SMAS 的未变换 LCF 是符合最小规模的阳性连通簇覆盖的 spot 数除以分母。两种分母分别为全部组织内白名单 spots 和该属的阳性 spots。置换固定每个属的阳性 spot 数，在组织内重新抽取位置。置换分数为 `1 - (1 + 不小于观测值的次数)/(1 + 置换次数)`。SMAS 是选择的 LCF 变换与置换分数的平均值。默认按 `SMAS_pos_raw > 0` 筛选，通过 `smas.score_column`、`smas.threshold` 可切换口径。

## 直接复用研究组的过滤文件

计数汇总读取一份去重后的排除表和一份分类参考表。合并表保留新版名单的 taxid 集合和旧版名单的精确名称集合。

| 文件名 | YAML 键，均在 `references.kraken2` 下 | 读取约定 |
|---|---|---|
| `animals_plantae_exclusions.tsv` | `exclusions` | 每行一个 `taxid`。非空的 `genus_name` 同时用于精确匹配，只影响命名的属矩阵，包括同名分类。 |
| `taxDB_data_rev.csv` | `taxonomy_names` | 表头包含 `taxID,higher_ID,name,rank`。通过父节点查找属祖先，并给物种和属矩阵提供名称。 |

使用 v1 文件或自定义名单时，可在基础配置中使用 `exclude_taxids` 和 `exclude_genus_names`，并省略 `exclusions`。叠加 v2 研究配置会清空这两个旧设置。未提供合并表或 taxid 名单时，代码根据 Kraken2 报告的缩进谱系排除 Metazoa（33208）和 Viridiplantae（33090）分支。未配置 `taxonomy_names` 时，从 Kraken2 报告读取名称和祖先属。命名矩阵还去除以 `synthetic`、`unclassified`、`uncultured`、`environmental samples` 开头的名称。PathSeq 和 SMTa 使用各自的库及谱系规则，SMAS 使用各自分支输出的属矩阵。

在仓库根目录解压。`config/config.yaml` 需要填写 PlusPF 数据库、CHM13 索引和样本表的实际路径。示例叠加配置会读取解压后的两份数据文件。 [下载过滤包](https://github.com/Omicslab-Zhang/SpatialMicrobe/releases/download/filters-v2/spatialmicrobe_kraken2_filters_v2.tar.gz) · [软件安装和参考库下载说明](docs/full-workflow.md#download-reference-databases)

```bash
tar -xzf spatialmicrobe_kraken2_filters_v2.tar.gz
snakemake genus_matrices --configfile config/config.yaml config/kraken2.study.example.yaml --cores 16 --dry-run
snakemake genus_matrices --configfile config/config.yaml config/kraken2.study.example.yaml --cores 16 --rerun-incomplete
```

也可在自己的配置文件中填写以下路径。

```yaml
samples: config/samples.tsv
methods: [kraken2]
output_dir: results

min_positive_spots: 2
kraken2:
  confidence: 0.05
  memory_mapping: false

references:
  kraken2:
    db: /path/to/kraken2_pluspf
    host_bowtie2_prefix: /path/to/CHM13
    exclusions: references/kraken2/animals_plantae_exclusions.tsv
    taxonomy_names: references/kraken2/taxDB_data_rev.csv

smas:
  enabled: true
  permutations: 300
  seed: 42
  score_column: SMAS_pos_raw
  threshold: 0.0
```

`taxDB_data_rev.csv` 的原始快照约 120 MiB。Release 压缩包包含合并排除表、分类参考表和各文件的校验值。 [过滤包版本和校验值](https://github.com/Omicslab-Zhang/SpatialMicrobe/releases/tag/filters-v2)

## 独立运行 SMAS

输入矩阵支持 TSV 和 CSV。第一列是微生物名称，其余列是 spot 或 bin ID。坐标表可用 `barcode,x,y`，并可添加 `in_tissue` 标记。已有 10x 表头坐标也可直接使用，旧版无表头坐标表可先用 `workflow/scripts/visium.py prepare` 标准化。下面使用矩阵列确定待评分的空间位置。如果输入矩阵省略了零计数位置，可在坐标文件与输出文件之间传入完整的 barcode 白名单。

```bash
python workflow/scripts/smas.py genus_counts.tsv coordinates.csv \
  smas_genus.csv genus_smas_filtered.tsv --sample-id sample_01 \
  --permutations 300 --seed 42 --score-column SMAS_pos_raw --threshold 0
```

## SMAS 筛选后的八项可选分析

将上一步的 `genus_smas_filtered.tsv` 填入配置的 `counts` 字段，再用 `plots` 选择组织 QC、空间图、cluster 检出比例气泡图、基因表达热图、Scanpy TrackPlot、相关性、细胞类型关联或两区域比较。若要换阈值，提供过滤前的矩阵、同一切片的评分表及新阈值即可复用已有评分。

例如，`"plots": ["spatial", "bubble"]` 只输出空间图和气泡图。气泡面积对应所选菌在该 cluster 的阳性 spot 数除以有效 spot 数。选择细胞类型关联时，可用已注释的单细胞参考和空间宿主原始计数计算 spot 比例，也可直接导入比例表或指定 cluster，并为深度校正提供宿主计数。[八项方法、输入字段及运行命令](docs/post-smas.zh-CN.md) · [可直接修改的配置](examples/downstream/plots.json)
