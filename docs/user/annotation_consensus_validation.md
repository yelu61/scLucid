# Annotation 共识评分优化与独立研究验证

2026-10-15。**代码、开发供体调参及独立公共数据比较均已完成；本轮不支持将新方法升级为通用默认方案。**

新增 `auroc_consensus` 修复了三个已定位的决策机制：负 marker 单次命中不再硬否决、
共享 marker 不再通过最大值代替整套签名、删除竞争候选不再降低绝对支持要求。
独立研究中库外错误强配减少，但库内拒判显著增加，T 家族和细亚型能力没有得到改善。
所有失败结果与开发试验均保留。公共 API 的默认 `overlap` 不变，Step2 的可选 marker
功能仍默认关闭；新方法不自动写入最终细胞标签，仍需人工复核。

## 代码改变与决策含义

对每个基因计算 `e_g = clip(2*AUROC_g-1, 0, 1) * pct_in_g`。候选得分为：

```text
positive = sum(e_g for measured positive markers) / number of expected positive markers
negative = sum(e_g for measured negative markers) / number of expected negative markers
score = max(0, positive - negative_penalty * negative)
```

空签名的分母保护为 1；无可比较的阳性证据直接拒判。缺失 marker 记零，不能因特征缺失而
抬高签名均值。支持 marker 仍须 `AUROC > min_auc`、检测率达到阈值且群内检测率高于群外。
支持数和支持比例同时达标后，再检查绝对得分和候选分差。负 marker 命中仍完整保留供复核。

- **软负证据**：最大扣分由 `negative_penalty` 限制，多个身份阳性 marker 不会因一次负 marker 命中被无条件否决。
- **完整签名**：按预期签名平均，并要求多个 marker 共同支持；`marker_summary` 在新方法中只改变诊断汇总列，不能把评分切回最大值。
- **绝对拒判**：分数与支持资格不依赖候选数量；去掉正确候选不会让不充分的剩余签名自动合格。相对 margin 仍可能变化，因此这不是完备的未知类型识别器。
- **层级回退**：子层级不充分则保留已支持父级；一个父级内只有一个 cluster 时无法做组内对照，继续保留父级。
- **可审计参数**：保存阳性/阴性分数、支持比例、拒判原因、签名 hash、完整参数和分层实际参数。分数不是概率。

另支持层级专用的 `refinement_min_confidence` / `refinement_min_score_margin`；默认 `None`
继承根层。平铺 API 明确拒绝非空层级专用参数，Step2 在切换平铺时过滤并同时记录所选/实际执行配置。
开发阶段试过放宽这些阈值，但没有选中。详见 [API](../api/analysis.md#marker-annotation-evidence-and-review)。

## 开发隔离、选择规则与冻结

只使用 Hao day 0 的 **P1/P2，共 4,000 个细胞**进行参数选择。P3–P8 的旧验证已经揭示结果，
本轮没有把它们当作独立确认集，也没有再用其标签选参数。
原 marker 面板和 ontology 原样保留，没有按供体添加或删除 marker。

首先在运行预测前保存 初始设计（仓库文件 `validation/fixtures/annotation_consensus/development_design.json`）：
6 组 `min_confidence={0.15,0.25,0.35}` × `min_support_fraction={0.4,0.6}`。
目标为三级宏 F1 的平均值，减去 `0.5 × 库外错误强配率` 和 `0.25 × 库内严格 Unknown 率`；
后两项对移除 NK、移除 CD8 两场景取均值。资格约束是大类宏 F1 不低于 B overlap 减 0.03。
每次先在供体内计算指标，再供体等权；没有细胞级显著性检验。

首轮细亚型 F1 全为零，故在独立预测前记录 开发设计修订（仓库文件 `validation/fixtures/annotation_consensus/refinement_design.json`），
固定选中的根层参数，追加 6 组非根层 score `{0.03,0.05,0.10}` × margin `{0.01,0.05}`。
沿用同一目标函数，并把原选中方案作为候选保留。放宽阈值虽增加部分家族分辨率，
却增加库外错误；最终仍选择原方案，未隐藏这一追加开发过程。

最终参数：`min_overlap=2`、coverage `0.25`、detection `0.1`、AUROC `0.55`、
score `0.25`、support fraction `0.4`、margin `0.05`、negative penalty `0.25`。
根层与细化层使用相同阈值。Step2 中两个 refinement 值为 `None`，等价于冻结配置中的 `0.25/0.05`。

| P1/P2 开发结果（供体等权） | B overlap | C 旧平铺 | D 旧层级 | F 新层级 |
| --- | ---: | ---: | ---: | ---: |
| 大类宏 F1 | 0.9011 | 0.1107 | 0.4343 | 0.9134 |
| 家族宏 F1 | 0.5812 | 0.0940 | 0.3048 | 0.5046 |
| 细亚型宏 F1 | 0.1815 | 0.0233 | 0.1751 | 0.0000 |

因此开发数据也没有支持“所有层级都改善”。完整 [初始网格](../assets/annotation_validation/consensus_independent/development_grid.tsv)、
[追加网格](../assets/annotation_validation/consensus_independent/refinement_grid.tsv)、
[最终选择](../assets/annotation_validation/consensus_independent/final_profile.json)均保留。
[冻结记录](../assets/annotation_validation/consensus_independent/validation_freeze.json)含源代码、面板、预处理脚本及参数的 SHA256，
生成时间早于独立研究第一次注释。独立结果出现后没有再修改注释实现或调参。

## 独立公共研究及参考质量

使用 Kotliarov 2020 的基线 PBMC CITE-seq，与 Hao 的开发供体属于不同研究。
公开数据包含 20 位健康受试者，10 位高、10 位低疫苗应答者，两个实验批次。
[原始研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC8392163/)、
[作者数据仓库，CC BY 4.0](https://nih.figshare.com/articles/dataset/11349761)。

下载原始预处理/去混样后的 `H1_day0_demultilexed_singlets.RDS`，499,125,113 bytes，
官方 MD5 `98230b5545d7590e4fbd0e7f71a53f10` 校验一致。
该输入对象实际含 58,654 个元数据细胞、87 个 ADT 特征；论文最终分析为 53,201 个细胞和
82 个表面蛋白，两者处于不同处理阶段。RNA 槽还含额外 droplets，按元数据 barcode 严格匹配后才抽样。

每位供体按 `SHA256(42|donor|source_cell_id)` 排序取 1,000 个细胞，共 **20,000 × 32,738**。
原始元数据均标为 HTO Singlet、demuxlet SNG 且两者一致。没有按参考类型或预测结果选择细胞。
计数非负且为整数，RNA/ADT/元数据 ID 与顺序核验一致。传给注释的对象仅有匿名 ID、RNA 和 cluster。

此原始对象没有作者细胞身份标签，不能假称有作者金标准。参考完全由 ADT 构造：
按批次、marker 在 `log1p(ADT/total_ADT*10000)` 上拟合两分量 GMM，采用预先固定的
最小分量比例 0.05、分离度 1.5 pooled SD、10 次 bootstrap 平均分类一致性 0.9；
后验 ≥0.9 / ≤0.1 分别定义阳性/阴性。门控不读取 RNA 或 annotation 输出。
这些是**蛋白表型代理参考**，不是经过专家裁定的完整细胞身份金标准。

[主参考协议](../assets/annotation_validation/consensus_independent/protocol.json)实际遇到以下限制：

- CCR7/CD197 在两个批次均不满足分离度要求，因此 naive 参考全部留空，不得据此声称验证过 naive/memory 分辨能力。
- CD14 虽过分量级 QC，却没有后验 ≥0.9 的阳性；主协议要求 T 同时 CD14 阴性，导致 CD4 严重欠覆盖；Monocyte 参考为零。
- CD56 的低分量靠近零计数，NK 门可能部分反映检出/未检出。NK 结果只能解释为严格组合门控下的代理标签结果。
- 主参考有大类 4,996、家族 4,601、memory 亚型 654 个可评价细胞。其中 CD4 仅 116，CD8 2,291；不应将这些选择后结果外推至全部 20,000 个细胞。

仅在 ADT 质控后、读取任何 annotation 性能结果前，另行冻结了
[T-only 敏感性协议](../assets/annotation_validation/consensus_independent/reference_sensitivity_protocol.json)：
去掉 T 门中的 CD14 阴性要求，保留 CD3+CD19-、CD4/CD8 互斥及全部原有后验/模型；
其他谱系不纳入该敏感性评价。得到 T 12,459、CD4 7,414、CD8 3,977、memory 3,735 个参考。
这是新增参考稳健性分析，**不替代原主终点，也不调整 RNA 方法**。
两套参考都不支持 naive。详见 [ADT 质量审查](../assets/annotation_validation/consensus_independent/adt_quality_review.json)。

## 前后比较：相同细胞、面板、聚类与评价规则

B/C/D 从修改前完整源码快照运行；E 为新评分平铺，F 为新评分层级。
20 供体 × 3 场景 × 5 方法 = **300 次注释，300,000 条逐细胞预测**。
新旧进程使用相同匿名 counts、完整面板/移除 NK/移除 CD8 场景、normalize 10,000、
2,000 HVG、PCA30、15 邻居、Leiden 0.6、seed 42。逐供体 cluster 文件 hash 完全相同。
删除候选分支不删除对应真实细胞。所有参考、供体 ID 和真值划分都在注释输入之外。

主参考完整候选库结果，均为 20 供体等权均值；Unknown/过粗父级在需要更细标签时计为错误。
宏 F1 仅平均该供体实际有参考支持的类别；未确认参考不计成正确 Unknown。

| 方法 | 大类一致率 | 大类宏 F1 | 大类覆盖率 | 家族宏 F1 | memory 宏 F1 |
| --- | ---: | ---: | ---: | ---: | ---: |
| B overlap | 51.70% | 0.5141 | 71.86% | 0.2611 | 0.0125 |
| C 旧 AUROC 平铺 | 30.48% | 0.1945 | 56.71% | 0.0078 | 0.0235 |
| D 旧 AUROC 层级 | 67.67% | 0.5022 | 97.93% | 0.1817 | 0.0167 |
| E 新共识平铺 | 25.14% | 0.3641 | 33.09% | 0.2788 | 0.0000 |
| F 新共识层级 | 25.14% | 0.3641 | 32.27% | 0.2788 | 0.0000 |

F 的跨大类错误率由 D 的 30.26% 降到 7.14%，但大类宏 F1 和覆盖率都降低。
家族宏 F1 的增加包含 B/NK 粗类别，**不能解释为 CD4/CD8 分辨能力改善**。

库外四种结局互斥：严格 Unknown、正确祖先回退、错误细配、错误粗配；表中后两者合为错误强配。
同时给出库内严格拒判，避免将大量拒绝所有类型误称为优异拒判。

| 主参考场景 / 方法 | 库外严格 Unknown | 正确祖先回退 | 错误强配 | 库内严格 Unknown |
| --- | ---: | ---: | ---: | ---: |
| 移除 NK / B | 8.34% | 0% | 91.66% | 34.22% |
| 移除 NK / D | 55.39% | 0% | 44.61% | 2.62% |
| 移除 NK / E | 34.59% | 0% | 65.41% | 87.52% |
| 移除 NK / F | 95.52% | 0% | 4.48% | 88.91% |
| 移除 CD8 / B | 0.73% | 0.45% | 98.82% | 0.94% |
| 移除 CD8 / D | 0.78% | 7.45% | 91.77% | 3.14% |
| 移除 CD8 / E | 91.32% | 0% | 8.68% | 47.01% |
| 移除 CD8 / F | 91.28% | 0% | 8.72% | 48.42% |

完整五方法逐供体、逐类与配对差值见下方结果文件。层级对新评分的 NK 库外行为有帮助，
但本轮 F 主要通过严格 Unknown 拒判，没有形成可靠的正确祖先回退。

T-only 敏感性参考进一步显示代价：

| 指标 | B | C | D | E | F |
| --- | ---: | ---: | ---: | ---: | ---: |
| 完整库 CD4/CD8 家族宏 F1 | 0.0563 | 0.1084 | 0.3794 | 0.0000 | 0.0000 |
| 家族层覆盖率 | 25.26% | 23.34% | 88.30% | 3.37% | 3.37% |
| 移除 CD8 后错误强配 | 98.76% | 29.82% | 92.01% | 7.81% | 7.83% |
| 同场景库内严格 Unknown | 0.75% | 43.13% | 0.77% | 96.59% | 96.54% |

这里“覆盖”指输出一个该层级标签，未必正确；E/F 的少量家族输出并非正确 CD4/CD8。
因此新方法不能作为自动精细注释替代方案。开发样本 median RNA UMI 为 5,629，外部为 1,953；
检测率加权的绝对阈值可能受测序深度/平台和背景组成影响。这是可检验的解释，尚未通过因果实验确认。
没有依据这次外部结果重新降低阈值。

## 流程检查与交付

本轮相关测试 **186 passed、1 skipped**：评分与拒判、层级回退、缺失 marker 分母、
移除竞争候选后的资格不变、旧 AUROC 行为、输入隔离、API/config、Step2 参数指纹、
人工 mapping/复核/保存/重读/下游加载与 H5AD 证据持久化，并通过 11 项数据证据注册表检查。
跳过项为测试环境缺少指定 marker 数据库；使用 `--no-cov`，未把局部测试冒充全仓覆盖率验收。

小型聚合结果保存在 [consensus_independent](../assets/annotation_validation/consensus_independent/run_record.json)：
[逐供体指标](../assets/annotation_validation/consensus_independent/donor_metrics.tsv)、
[逐供体拒判](../assets/annotation_validation/consensus_independent/donor_rejection.tsv)、
[供体等权汇总](../assets/annotation_validation/consensus_independent/donor_equal_summary.tsv)、
[配对差值](../assets/annotation_validation/consensus_independent/paired_differences.tsv)、
[逐类结果](../assets/annotation_validation/consensus_independent/per_class_metrics.tsv)。

本地完整原始/准备数据：`data/external/kotliarov2020_annotation/`。
[可审阅的核心代码前后差异](../assets/annotation_validation/consensus_independent/before_after_annotation.patch)也已保存。
修改前完整源码快照及全部开发运行：`validation_outputs/annotation_consensus_development/`。
独立研究修改前后逐细胞预测、逐基因/候选证据与完整 manifest：
`validation_outputs/annotation_kotliarov_independent/{before,after}/`。
旧 Hao 报告与数字保留于 [历史多供体验证](annotation_multidonor_benchmark.md)。
大矩阵不随文档分发；公开下载链接、官方 MD5、脚本、选样规则和 hash 均留存。

复现需项目科学计算环境；输出目录必须为空，不覆盖已冻结结果：

```bash
python validation/analysis/develop_annotation_consensus.py
python validation/analysis/refine_annotation_consensus.py
python validation/analysis/prepare_kotliarov_annotation_benchmark.py \
  --source data/external/kotliarov2020_annotation/H1_day0_demultilexed_singlets.RDS \
  --output-dir data/external/kotliarov2020_annotation/prepared \
  --rscript /usr/local/bin/Rscript
python validation/analysis/validate_annotation_consensus.py --source before \
  --input-h5ad data/external/kotliarov2020_annotation/prepared/counts.h5ad \
  --truth-tsv data/external/kotliarov2020_annotation/prepared/truth.tsv \
  --output-dir validation_outputs/annotation_kotliarov_independent/before
python validation/analysis/validate_annotation_consensus.py --source after \
  --input-h5ad data/external/kotliarov2020_annotation/prepared/counts.h5ad \
  --truth-tsv data/external/kotliarov2020_annotation/prepared/truth.tsv \
  --output-dir validation_outputs/annotation_kotliarov_independent/after
python validation/analysis/prepare_kotliarov_sensitivity_reference.py
python validation/analysis/summarize_annotation_consensus.py
```

开发命令需要保留的 before_snapshot；独立运行强制核验冻结源码，避免用后来实现覆盖本轮结论。
T-only 敏感性使用已冻结 posterior 文件及其独立协议重算参考，绝不重跑或选择 annotation。
重现脚本默认只读核验；20,000 行全部字段及 TSV 字节与原参考完全一致，见
[重现检查](../assets/annotation_validation/consensus_independent/reference_reproduction.json)。
未来若继续改进，需要新的开发/独立确认安排；本次外部研究结果已揭示，不能再称为未使用的测试集。
