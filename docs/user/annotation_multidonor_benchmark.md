# 多供体相近亚型与拒判验证：Hao CITE-seq

2026-10-14。状态：**自动验证完成；当前新增方法不宜替代基础方法作为默认方案。**

2026-10-15 后续：针对本轮失败已实现可选共识评分，仅在 P1/P2 调参，并完成独立
Kotliarov 20 供体验证。库外强配减少，但覆盖率与 T 细分明显受损，仍不作为通用默认升级。
见 [优化与独立验证报告](annotation_consensus_validation.md)。以下历史方法、结果和当时结论保留不变。

本轮实际下载公开 RNA/蛋白矩阵，完成输入审计、供体划分、54 次注释、层级评价、
库外拒判实验和蛋白辅助核验。没有依据测试结果调整 marker、阈值或聚类参数。
层级方法改善了部分 CD4 naive/memory 的细化，但大类误注释明显增加，
尤其未能可靠拒绝候选库中缺失的 CD8 分支。以下保留成功和失败结果。

## 数据、参考标签和供体隔离

数据为 Hao 等人的 PBMC CITE-seq，经 UniVI 导出的公开 AnnData：161,764 个细胞，
8 位供体、接种前及接种后 day 3/day 7 共 24 个样本，20,729 个 RNA 特征、228 个 ADT。
[原始研究开放全文](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC8238499/fullTextXML)、
[导出数据说明](https://univi.readthedocs.io/en/latest/reproducibility/datasets.html)、
[Zenodo 22883697](https://zenodo.org/records/22883697)。

Zenodo 标注 CC BY 4.0；两个文件的官方 MD5 均验证一致。矩阵 `.X` 为 counts，
实际输入检查了非负性、整数性、RNA/ADT 条形码及元数据一致、ID 唯一性。
原文多层标签采用 RNA 与蛋白共同构建的 WNN 聚类和 marker 注释，因此属于
**多模态作者参考标签（silver）**，不是独立于 RNA 的金标准。
本次导出实际有 8/31/58 个三级标签，原文描述为 8/30/57；保留导出版本差异。

冻结设计保存在 `validation/fixtures/hao_annotation/design.json`：

- 仅选 day 0，避免把接种后的状态变化纳入本轮身份比较。
- 各供体按 `SHA256(42|donor|原始细胞ID)` 排序选前 2,000 个细胞；不按作者类型或预测结果抽样。
- P1、P2 共 4,000 个细胞只用于蛋白门限校准；P3–P8 共 12,000 个细胞用于测试。
- 每位测试供体独立完成固定预处理和聚类；三种方法与三个候选库场景共用该供体的聚类。
  不跨供体整合，也不让校准供体参与测试供体的 HVG、PCA 或图构建。
- 所有 RNA 注释输入仅含匿名细胞 ID、表达和 cluster；作者标签、蛋白、供体身份及划分字段均留在方法之外。

这是同一研究内的供体隔离验证，不等于独立研究或疾病组织的泛化验证。
当前 marker 方法无需学习分类器；供体划分主要隔离蛋白门限校准及测试预处理。

## 比较方法与评价规则

B 为**当前 overlap 基础方法**；C 为 AUROC/检测率平铺候选；D 为相同评分加父谱系内递归。
三组使用同一套既有 marker 节点。B/C 平铺全部 identity 节点，D 使用原父子关系。
历史版本 A 没有被重建，不能把本轮 B 称为历史原版结果。

RNA 统一 normalize 10,000、log1p；2,000 HVG、PCA30、15 邻居、Leiden 0.6、seed 42。
注释使用全部基因的非负表达。C/D 使用现有 Step2 的 coverage 0.25、检测率 0.1、
AUROC 0.5、score 0.5、margin 0.05 与 `max` 聚合；B 保留 overlap 自身门槛。
因此 B 对 C/D 比较评分和接受规则整体，C 对 D 才隔离层级路由的作用。

层级分为：大类 lineage、家族 family、细亚型 subtype。例如
`T cells → CD4+ T → CD4+ Tn / CD4+ Tm / Treg`，CD8 分支类似。
作者 TCM/TEM 合并为 memory；CD4 CTL、增殖状态只确认家族，不强制赋细亚型。
B intermediate、ASDC 等只评对应上级；Doublet、Platelet、HSPC、ILC、Eryth 不在
本次身份树内，保留在聚类背景，但不凭空赋评估真值。

每位供体按该层级实际出现的已知真值类计算宏平均 F1，再对六位供体等权平均。
Unknown 或不够具体的父标签，对已确认细亚型算漏判；正确父标签不能算细亚型正确。
另存逐供体结果、各类支持数、完整混淆、全参考/库内两套指标及 D−B、D−C 配对差值。
没有把细胞当独立供体计算显著性。以下为描述性结果，无预注册优效验收阈值。

## 完整候选库的实际结果

表中均为六供体等权平均。可评价细胞分别为大类 11,789、家族 11,771、细亚型 10,030。
其余细胞在对应层级未确认，不填作正确 Unknown。

| 方法 | 大类一致率 | 大类宏 F1 | 大类覆盖率 | 家族宏 F1 | 细亚型宏 F1 | 细亚型覆盖率 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| B overlap | 80.52% | 0.8074 | 82.12% | 0.4695 | 0.1152 | 13.17% |
| C AUROC 平铺 | 19.55% | 0.1547 | 19.91% | 0.0946 | 0.0917 | 23.09% |
| D AUROC 层级 | 46.23% | 0.2624 | 91.23% | 0.1715 | 0.1490 | 44.92% |

D 相对 B 的宏 F1 差值：大类 **−0.5451**、家族 **−0.2980**、细亚型 **+0.0338**。
D 相对 C 分别为 +0.1077、+0.0769、+0.0572；优于本轮表现很差的 C 不意味着优于 B。
固定聚类的一致率上限均值约为大类 97.82%、家族 86.62%、细亚型 80.68%，
因此大类失误不能全部归咎于聚类混合。该上限只用于评价，未参与生成预测。

细亚型分项（每类在有参考支持的供体内等权 F1；以下各类均有六供体支持）：

| 相近类型 | 测试参考细胞数 | B | C | D |
| --- | ---: | ---: | ---: | ---: |
| CD4 naive | 1,021 | 0.000 | 0.000 | 0.674 |
| CD4 memory | 1,318 | 0.000 | 0.004 | 0.754 |
| CD8 naive | 666 | 0.000 | 0.000 | 0.000 |
| CD8 memory | 1,032 | 0.000 | 0.000 | 0.000 |
| Naive B | 486 | 0.000 | 0.000 | 0.000 |
| Memory B | 266 | 0.000 | 0.000 | 0.000 |

零分包含粗标签回退、拒判与错配，不都代表跨谱系错误。D 的 CD4 细化有局部价值，
但 CD8/B 细化和整体身份保持尚未达到可依赖程度。

## 候选库外拒判

不移除真实细胞，只从所有方法的候选库中删除指定分支，固定表达和聚类。
这测试的是**标签候选库外**行为，不声称基因或生物学类型从未见过。
删除 CD8 时仍允许父级 T markers 表达出泛 T 证据。

严格 Unknown、正确祖先回退、错误细配、错误粗配四种结果互斥且穷尽；
下表将后两者合为“错误强配”。库内拒判列为仍可在候选库评估的身份被输出严格 Unknown 的比例。

| 场景 / 方法 | 库外严格 Unknown | 正确祖先回退 | 错误强配 | 库内严格 Unknown |
| --- | ---: | ---: | ---: | ---: |
| 移除 NK / B | 65.77% | 0% | 34.23% | 20.56% |
| 移除 NK / C | 98.86% | 0% | 1.14% | 76.93% |
| 移除 NK / D | 16.36% | 0% | 83.64% | 10.03% |
| 移除 CD8 / B | 0.05% | 59.60% | 40.36% | 4.50% |
| 移除 CD8 / C | 97.33% | 0% | 2.67% | 76.48% |
| 移除 CD8 / D | 0.14% | 0% | 99.86% | 10.22% |

库外参考支持为 NK 1,429 个细胞、CD8 1,700 个细胞；表中是逐供体率的平均，
不是将细胞合并后的比例，舍入可能使行和略偏离 100%。
C 的高拒判率伴随大量库内细胞也被拒绝，不能单独视为胜出。
D 在删除相近 CD8 分支后几乎全部错误强配，当前层级路由没有提供可靠的库外保护。

## 独立蛋白辅助核验

仅在 P1/P2 的 ADT 上拟合每个 marker 的两分量 GMM，采用预设分离度、最小分量比例和
10 次 bootstrap 稳定性规则；六个 CD3/CD4/CD8 克隆门均通过。要求两个 CD3 克隆阳性，
以及 CD4/CD8 两组克隆互斥；弱信号和双阳/双阴不赋家族标签。
分量 posterior ≥0.9/≤0.1 是门控模型阈值，不是身份正确率的校准概率。

测试集中得到 4,126 个高置信 T 表型，2,649 个 CD4/CD8 家族表型；
后者占各供体全部抽样细胞的 14.45%–27.65%。它是选择后的蛋白表型参考，
不能把结果推广到未通过门控的细胞。面板无 CCR7，因此**未建立独立蛋白 naive/memory 真值**。

| 完整候选库，蛋白参考 | B | C | D |
| --- | ---: | ---: | ---: |
| CD4/CD8 家族一致率，未细化计错 | 13.20% | 0.03% | 42.99% |
| CD4/CD8 家族宏 F1 | 0.1522 | 0.0005 | 0.3519 |
| CD4/CD8 家族覆盖率 | 15.85% | 1.24% | 80.74% |

这支持 D 在 T 内提供更多细化，但仍远未达到可靠准确性。
仅依据蛋白 CD8 表型重新评价删除 CD8 分支的拒判，D 的错误强配率仍为 **99.29%**，
严格 Unknown 仅 **0.71%**；B 正确祖先回退约 55.95%，C 严格 Unknown 约 94.66%。
这一补充核验只重算已冻结预测，没有重新注释或调整门限。

## 失败定位与使用建议

核查未发现本轮树结构接错、方法输入泄漏、或不同场景共享修改的证据。
P3 根层候选与平铺对应候选的分数一致，层级背景细胞数也与路由吻合。
可追踪的例子包括：

1. P3 cluster 3 的已评价参考全为 Monocyte。Monocyte 分数 0.99893，却因 PECAM1
   触发负 marker 硬否决，转选 DC。说明当前负 marker 定义与硬门限在该背景下不适用。
2. B-rich cluster 4 的 DC 分数 0.98545 高于 B 的 0.95672，源于共享 marker 对 max 聚合的影响；
   两者差距不足，最终拒判。不能将高分当作已校准概率。
3. CD8-rich cluster 6 中 Gamma delta T 的 0.88905 分数主要来自 NKG7，
   而 TRDC 检出率仅 7.56%。移除 CD8 候选后，剩余候选的 margin 反而扩大，继续错误强配。

这些是本轮保存的候选/基因证据支持的诊断，不是经新实验确认的细胞身份裁定。
建议保持新增方法可选，保留人工复核。下一轮开发应优先检验：上下文适配的负 marker、
多个身份特异 marker 的共同支持、以及不依赖剩余候选相对差距的库外拒判。
这些改动本轮**没有实施**。P3–P8 结果已揭示，未来据此优化后重跑应标为开发后再评估，
更强的确认仍需未使用的外部供体/研究。

## 文件、复现与工程检查

- [逐供体指标](../assets/annotation_validation/hao_multidonor/donor_metrics.tsv)
- [供体等权汇总](../assets/annotation_validation/hao_multidonor/donor_equal_summary.tsv)
- [库外拒判汇总](../assets/annotation_validation/hao_multidonor/donor_equal_rejection_summary.tsv)
- [相近亚型分项](../assets/annotation_validation/hao_multidonor/subtype_summary.tsv)
- [独立蛋白拒判](../assets/annotation_validation/hao_multidonor/protein_equal_rejection_summary.tsv)
- [来源、版本、参数和校验和](../assets/annotation_validation/hao_multidonor/run_record.json)

完整本地结果在 `validation_outputs/annotation_hao_multidonor/`，含 108,000 行
细胞×方法×场景预测、各供体聚类、54 组候选/marker 证据与参数，以及全部混淆矩阵。
数据及校准记录在 `data/external/hao_citeseq/prepared/`；矩阵未打包进 Git。
没有代签人工复核，也没有生成已获人工批准的 Step2 下游对象。

下载源为 Zenodo 记录中的 `hao_citeseq_pbmc_rna.h5ad`、`hao_citeseq_pbmc_adt.h5ad`；
MD5 分别为 `a662a8d96be9aaa584aee1c33c37b8d2`、`907f91cbf68cc5d1f8e3657b66d0c1b0`。
已有项目环境中可依次执行；输出目录须为空，避免覆盖已完成证据。

```bash
python validation/analysis/prepare_hao_annotation_benchmark.py \
  --rna data/external/hao_citeseq/rna_parallel.h5ad \
  --adt data/external/hao_citeseq/adt.h5ad \
  --output-dir data/external/hao_citeseq/prepared_reproduction
python validation/analysis/run_multidonor_annotation_benchmark.py \
  --input-h5ad data/external/hao_citeseq/prepared_reproduction/counts.h5ad \
  --truth-tsv data/external/hao_citeseq/prepared_reproduction/truth.tsv \
  --protein-truth-tsv data/external/hao_citeseq/prepared_reproduction/protein_truth.tsv \
  --marker-toml validation/fixtures/hao_annotation/panel.toml \
  --ontology-json validation/fixtures/hao_annotation/ontology.json \
  --output-dir validation_outputs/annotation_hao_reproduction
python validation/analysis/summarize_hao_annotation_benchmark.py \
  --result-dir validation_outputs/annotation_hao_reproduction \
  --prepared-dir data/external/hao_citeseq/prepared_reproduction \
  --output-dir validation_outputs/annotation_hao_reproduction/summary
```

本轮新增八项回归检查，连同上一轮四项，共 **12 项针对性测试通过**（`--no-cov`），
覆盖供体隔离、方法输入标签隔离、粗标签/Unknown 计分、缺失类别不误罚、库内/库外分母、
蛋白缺失细粒度真值，以及小型完整多供体执行。全库覆盖率未重新验收。
数据注册表另有 11 项检查通过，本轮合计 23 项针对性检查；同时核对了 54 组运行、
108,000 行预测、共享聚类、输入/源码校验和与四类拒判计数的完整性。
