# 患者级研究任务：组成、状态、纵向变化与生态共变

日期：2026-09-18。承接四个主目录 notebook 和 Q1/Q2 规划，落实可逐步调用的函数。本轮没有改动主目录 notebook 的 cell 顺序、默认执行范围或 Step2 最后的 split。提供带 `# %%` 分段的合成示例 `examples/02_key_api/sample_research_tasks.py`，可在交互编辑器中逐段执行。

2026-09-25 更新：真实项目使用 Q1 专用入口（仓库路径 `examples/02_key_api/q1_composition_state.py`），显式提供输入与研究规格；原综合示例保留合成专用断言。组成表增加持久列 `population_universe`、`state_min_cells`，CSV 往返不再丢失分母/覆盖定义；比较前核对完整样本×群体表，旧导出缺字段时需重建。实际 H5AD categorical 样本名导致分母变成分类数据的问题已修复。当前执行范围和剩余数据条件见 [Q1 catalog](CLAIM_EVIDENCE_MAP.md#current-executable-scope-2026-10-05) 与 [roadmap](roadmap/index.md)。

## 已修复的两个入口

- `EcosystemAnalyzer.identify_ecosystem_subtypes` 必须指定 `sample_key`，先形成每样本一行的组成矩阵，再检查样本数、不同组成数与聚类数。指定 `patient_key` 时拒绝一个患者贡献多个样本；重复取样应先按研究设计选取/汇总。类别结果是探索性 KMeans 组成分组，不是经过独立验证的生态型。组成表没有出现的细胞类型填零，不为未使用 categorical 水平生成伪群体。
- `analyze_treatment_response_trajectory` 必须指定 `patient_key` 和 `sample_key`。按真实样本保留患者、时间、治疗和应答；样本内不一致的 metadata 报错。不同患者同一时间点不再合并，也不再用一位患者的应答标签代表整组。结果为克隆多样性描述表，不能证明谱系方向或治疗效应。

## 六个可直接调用的公共 API

| 入口 | 输出 | 关键约束 |
|---|---|---|
| `scl.al.build_population_features` | 样本×细胞群的计数、分母、比例、CLR、状态均值、覆盖及 metadata | 全部观测到的细胞群构成固定分母；缺失群体的丰度为零、状态为 NaN；低细胞数状态不进入检验 |
| `scl.al.compare_population_features` | 分开标记的丰度/状态效应、95% 区间、有效样本数、缺失情况、p/q | 复用 `compare_sample_scores`；Welch 或配对 t；BH 覆盖本次调用所有有限 p 值，不合成机制分数 |
| `scl.al.leave_one_unit_out_scores` | 完整分析、逐单位遗漏结果、影响摘要 | 可省略患者或队列；同一患者所有细胞群/访视一起省略；失败/不可估计的遗漏分析也保留，不能据此按显著性删患者 |
| `scl.al.compare_paired_changes` | 患者内变化、配对覆盖表、两组变化量之差 | 两个实际访视、独立应答组；缺失配对不插补；重复患者/访视/细胞群要求先显式汇总 |
| `scl.tumor.analyze_ecosystem_covariation` | 患者特征表、全部声明边、分析设置 | 每独立单位一行；Pearson/偏相关、BH、患者 bootstrap 稳定性；返回样本量/缺失/不可估计原因 |
| `scl.tumor.validate_ecosystem_covariation` | 固定边列表的独立验证效应及方向一致性 | 定义版本、特征、协变量类型和边列表保持；拒绝患者 ID 重叠；不按验证结果重选边 |

组成表复用已有 `compute_celltype_proportion`，CLR 复用已有 `composition_transform`，状态均值复用 `summarize_sample_scores`，效应检验复用 `compare_sample_scores`。本轮新增的是研究任务的输入输出与协调，不在 notebook 内重写统计函数。

## 可交互调用的最小例子

```python
features = scl.al.build_population_features(
    adata, sample_col='sample_id', population_col='cell_type',
    score_keys=['program_score'],
    metadata_cols=['patient_id', 'condition', 'time', 'response'],
    min_cells=20, denominator='all retained cells in reviewed atlas',
)

joint = scl.al.compare_population_features(
    features, score_keys=['program_score'], sample_col='sample_id',
    population_col='cell_type', condition_col='condition',
    contrasts=[('before', 'after')], experimental_unit_col='patient_id',
    pairing_col='patient_id', method='paired_t',
)

change = scl.al.compare_paired_changes(
    features, unit_col='patient_id', time_col='time', condition_col='response',
    baseline='before', followup='after', contrast=('NR', 'R'),
    score_keys=['abundance_clr', 'program_score'], groupby='cell_type',
)
```

研究设计不满足配对/独立条件时不能直接照搬例子。应答必须在患者内一致；多区域/同一访视多个活检不能当多个患者。`compare_paired_changes` 当前支持两访视变化量比较，不是通用不平衡纵向混合模型，也不声称疗效获益预测或因果效应。

## 生态分析的定义和边界

- CLR 特征应来自固定细胞群集合；记录分母和伪计数。默认先对 counts 加 0.5，再归一化和中心对数比；低细胞深度下应检查伪计数/分母敏感性。CLR 相关仍然依赖组成约束，不等于绝对细胞丰度关系。
- 程序特征需冻结基因列表、评分方法、层及注释定义。`feature_definition` 是用户声明的版本，函数不能从数值表自动核验原始基因列表。
- 生态函数要求 `feature_scale='clr'` 或 `'program_score'`，不自动把原始闭合比例当成独立连续量。可调整预先指定的连续/分类协变量；每条边按成对完整观察分析，缺失数单独输出。矩阵秩不足、常数残差、样本不足均保留为不可估计行。
- 默认 200 次患者 bootstrap；百分位区间只有在至少 20 次且至少 80% 重采样有效时才输出。方向一致性是稳定性描述，不能当 p 值或“协同概率”。完整/调整后相关的参数检验有线性与分布假设；bootstrap 也不是独立队列验证。
- 验证集使用发现集完整声明边列表与同一设置。患者 ID 需跨队列统一；字符串无重叠不自动证明真实个体或数据来源独立。方向一致和验证集 q 值分别呈现，不给自动“已证实机制”标签。
- 没有强制发现网络模块或固定数量生态型。本轮未实现 CoVarNet、cNMF、TCR/BCR 分析，也未新增混合模态证据合并算法。已有空间、程序评分和克隆工具可继续提供各自来源的证据。

统计实现依据的接口文档：[SciPy Pearson correlation](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.pearsonr.html)、[statsmodels multiple testing](https://www.statsmodels.org/stable/generated/statsmodels.stats.multitest.multipletests.html)。偏相关采用线性残差相关，检验自由度扣除调整设计的秩；测试中另以独立构建设计矩阵和残差重算校对。

## 验证

- 新测试覆盖：样本级生态聚类；患者与应答不混合；组成变化与状态变化分离；缺失群体/访视；错误配对/重复观测；留一患者和整队列；独立计算的 CLR、Welch 检验、残差相关；混杂调整；固定种子重采样；独立队列重叠、特征定义和协变量类型变化。
- 分 cell 示例包含 12 位患者、24 个配对样本、960 个细胞；独立重算细胞计数和状态均值；产生 4 条组成/状态效应、48 条患者遗漏结果、4 条变化量比较及 3 条外部共变验证。
- 兼容性测试涵盖已有 scoring、proportion 和 Tumor 测试。精确计数、命令、源码哈希及示例输出表保存在 `sample_research_evidence_20260918/`。
- 本轮验证是工程/合成数据验证，不是独立真实队列的生物学有效性验证。Q1/Q2 获得可执行的有限范围实现，不能据此更新为已经完成全部科学验证。
