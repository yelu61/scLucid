# 公共真实数据注释验证：Zheng PBMC

状态：**自动试点已完成；未证明新增方法更准确；人工复核未执行。**

本轮已公开下载 Zhengmix8eq（ExperimentHub `EH1532`），完成 counts 检查、统一预处理、
三种注释方法运行、独立参考标签比对和结果保存。无需用户先提供数据即可复现本轮。
这是四个免疫大类的受控验证，不能替代[用户队列验证方案](annotation_real_data_validation.md)。

## 数据是否属于金标准

更准确的名称是**富集文库身份的近似真值**。原作者说明这些 PBMC 来自同一 Donor A，
采用 bead enrichment。标签与来源文库对应，不是每个细胞都有独立的 FACS 身份测定。
[作者原始说明](https://github.com/10XGenomics/single-cell-3prime-paper/blob/master/pbmc68k_analysis/README.md)
与 [Bioconductor 数据说明](https://bioconductor.org/packages/release/data/experiment/html/DuoClustering2018.html)
分别支持来源与混合数据集定义。

例如 NK 文库报告 FACS 纯度 92%，因此不一致可能来自富集杂质，不能全部认定为注释错误。
原始 10x 数据页标明 CC BY 4.0；Bioconductor 软件许可与衍生对象的分发条件分别记录，
本仓库只保存脚本、配置和汇总，不打包计数矩阵。
[10x NK 数据页](https://www.10xgenomics.com/datasets/cd-56-plus-natural-killer-cells-1-standard-1-1-0)

实际下载对象包含 3,994 个细胞、15,716 个基因 ID；重复 symbol 的 counts 求和后为
15,704 个 symbol，总 UMI 5,620,073。使用全部细胞，没有按预测效果挑选子集。
保留供应方 QC 结果，未再按注释标签筛细胞。八个来源文库只映射为四个可比较大类：

| 参考大类 | 细胞数 | 来源文库 |
| --- | ---: | --- |
| B cells | 499 | b.cells |
| Monocytes | 600 | cd14.monocytes |
| NK cells | 600 | cd56.nk |
| T cells | 2,295 | memory.t、naive.t、regulatory.t、cd4.t.helper、naive.cytotoxic |

五种 T 富集群体在生物学上可能重叠；不将它们视为互斥、逐细胞确认的亚型真值。
所有来源文库属于同一供体，细胞类型与富集文库存在混淆，不能做独立供体泛化推断。

## 冻结的比较条件

三组共享全基因 log1p 表达、2,000 HVG、PCA30、15 邻居、Leiden 分辨率 0.6、seed 42。
不缩放用于注释的表达，也不使用整合表达。marker 直接选自现有仓库资源，包含 B、T、NK、
Monocytes 四个根节点及 CD4/CD8 T 子节点；没有依据本轮表达或准确性改写 marker。

- **B：当前 overlap 控制组**，保留其默认门槛，不能冒充旧版本历史 A。
- **C：AUROC/检测率平铺候选**，使用全部相同 identity 节点。
- **D：AUROC/检测率层级候选**，使用相同节点及父子关系，父标签由自身预测。

C/D 采用现有 Step2 配置：`min_overlap=1`、`min_marker_coverage=0.25`、
`min_detection=0.1`、`min_auc=0.5`、`min_confidence=0.5`、`min_score_margin=0.05`、
`marker_summary=max`。B 保留 overlap 的 `min_confidence=0.05`、margin/coverage 门槛 0。
不同评分量纲不强行使用同一数值门槛；B 对 C/D 比较评分及其接受规则整体，C 对 D 才隔离层级作用。

原始细胞 ID 含文库类型，因此转换时生成不含类型的新 ID；原始映射单独保存。
注释方法只接收表达与无监督 cluster，不接收真值、原始文库标签或供体字段。
所有结果都保持待复核，未生成 Step2 的人工审核通过记录，也未交给下游作为正式注释。

首次 API 默认参数运行保留于 `validation_outputs/public_annotation_zheng8eq/`，用于工程审计。
正式结果采用 `_step2` 目录；对齐 Step2 的决定发生在查看准确性指标之前，未根据结果挑选参数。
本轮仍是探索性试点，没有预注册的优效验收阈值。

## 实际结果

| 方法 | 大类一致率（Unknown 计错） | 宏平均 F1 | 标签覆盖率 | 已给标签的一致率 |
| --- | ---: | ---: | ---: | ---: |
| B 当前 overlap | 99.324% | 0.991432 | 100% | 99.324% |
| C AUROC 平铺 | 99.324% | 0.991432 | 100% | 99.324% |
| D AUROC 层级 | 99.324% | 0.991432 | 100% | 99.324% |

三组的 3,994 个大类预测完全一致：3,967 个与文库参考一致，27 个不一致。
固定七个 cluster 各分配一个大类时，理论最高一致率也为 99.324%；该上限仅在评价时
根据参考标签计算，没有用于选择预测。当前大类任务不足以区分三种方法的性能。
D 对三个 T cluster 保留 T cells 粗标签，没有成功细化，因此本轮也未验证 CD4/CD8 层级准确性。

以下完整混淆表三组相同，行为参考，列为预测：

| 参考 / 预测 | B | Mono | NK | T | Unknown |
| --- | ---: | ---: | ---: | ---: | ---: |
| B | 499 | 0 | 0 | 0 | 0 |
| Mono | 5 | 588 | 1 | 6 | 0 |
| NK | 1 | 0 | 591 | 8 | 0 |
| T | 3 | 1 | 2 | 2,289 | 0 |

单次注释计时 B 0.601 秒、C 0.065 秒、D 0.093 秒；共同预处理约 2.49 秒。
这是同进程固定执行顺序的观察，可能受缓存影响，未做计时重复或峰值内存测量，不能据此声明稳定加速。
没有按细胞重采样来制造供体置信区间。库外拒判、人工省时、疾病组织泛化与历史 A 均未验证。
目前应保持新增方法可选，不能据此把它设为已证明优于原流程的默认方法。

## 已保存的结果与复现

可版本管理的结果：

- [总指标](../assets/annotation_validation/public_zheng8eq_step2/metrics.tsv)
- [各类 precision、recall、F1](../assets/annotation_validation/public_zheng8eq_step2/per_class_metrics.tsv)
- [来源、输入/源码 SHA256、参数与软件版本](../assets/annotation_validation/public_zheng8eq_step2/run_record.json)

完整本地输出位于 `validation_outputs/public_annotation_zheng8eq_step2/`：
`cell_predictions.tsv`、三组 cluster evidence、候选/marker 证据、混淆矩阵、
`discordant_cells_for_review.tsv`（27 个不一致细胞）、`manifest.json` 和
`prepared_unreviewed.h5ad`。原数据及来源元数据位于 `data/external/zheng_enriched/`。
汇总表可追踪到同一份已完成运行；大型数据与生成对象均被 Git 忽略。

在项目已配置好的 Python/R 环境中，从项目根目录执行。R 需要 SingleCellExperiment 和 Matrix；
脚本不会安装包。结果目录须不存在或为空，以免覆盖已有证据。

```bash
mkdir -p data/external/zheng_enriched
curl -L --fail 'https://mghp.osn.xsede.org/bir190004-bucket01/ExperimentHub/DuoClustering2018/data/sce_full/sce_full_Zhengmix8eq.rds' -o data/external/zheng_enriched/sce_full_Zhengmix8eq.rds
python validation/analysis/prepare_zheng_annotation_benchmark.py --rds data/external/zheng_enriched/sce_full_Zhengmix8eq.rds --output-dir data/external/zheng_enriched/prepared
python validation/analysis/run_public_annotation_benchmark.py \
  --input-h5ad data/external/zheng_enriched/prepared/counts.h5ad \
  --truth-tsv data/external/zheng_enriched/prepared/truth.tsv \
  --marker-toml validation/fixtures/public_annotation/pbmc_panel.toml \
  --label-mapping validation/fixtures/public_annotation/zheng_truth_mapping.json \
  --prediction-mapping validation/fixtures/public_annotation/prediction_mapping.json \
  --output-dir validation_outputs/public_annotation_zheng8eq_reproduction \
  --dataset-id Zhengmix8eq_EH1532 \
  --reference-description 'Single-donor enriched-library identity proxy' --save-prepared
```

源 RDS 的 SHA256 应为 `7de3bc536ca8f630746df8c3d21db1f1d2b87323eebaf2ceece874e471272ace`。
输入审计同时检查了 counts 的非负性、整数性、唯一 ID、标签一一对应及基因合并。
四项新增测试通过，覆盖 Unknown 计分、零覆盖、聚类上限，以及带标签隔离检查的小型完整运行。
连同数据注册表检查，共 15 项针对性测试通过（`--no-cov`）。首次对子集启用全库覆盖率时，
测试本身通过但未达到全库 50% 覆盖率门槛；本轮不声称完成全库覆盖率验收。

## 下一阶段需要什么

后续已完成 [Hao 多供体相近亚型与拒判验证](annotation_multidonor_benchmark.md)：
六位测试供体、三种候选库场景及独立蛋白辅助核验。该更难基准暴露了新增方法的明显失败，
不能将本页 Zheng 简单大类任务的高一致率推广到细亚型或库外拒判。

更有区分力的验证应包含独立供体、相近亚型和明确库外类型，并保留蛋白或分选证据。
已核实的第二候选为 RA/OA 滑膜数据：作者公开元数据包含 5,265 个细胞、21 个样本供体及
T/B/Monocyte/Fibroblast 四类。公开 viewer 的矩阵是 log2CPM，不能当 raw counts 进入本轮流程。
原 counts 可按作者 ImmPort 指南获取；本轮没有获取或运行它，也没有把 RNA 细分 cluster 当独立真值。
[原论文](https://www.nature.com/articles/s41590-019-0378-1)、
[作者矩阵读取代码](https://github.com/immunogenomics/amp_phase1_ra_viewer/blob/master/R/load-data.R)、
[原数据下载说明](https://immunogenomics.io/guides/immport-download/)。

公开数据能自动完成输入审计、候选注释、指标比较和保存；分选杂质裁定、细亚型可靠性和
人工复核耗时仍需独立证据或真实人员参与，不能由脚本代签。
