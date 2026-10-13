# 公共 API 复核与 Step2 注释流程更新

> 后续已修复本文记录的 pseudobulk 连续协变量问题，并增加聚类邻居图检查及 Tumor 推断边界修复。参见 [核心可靠性更新](core_reliability_improvements_20260917.md)。下表保留本次初始审查记录。

日期：2026-09-17。范围为主目录四本通用 scRNA notebook 及其直接调用的 scLucid 函数。保留逐 cell 参数调整、绘图、人工判断和最后的 split；未使用 scrna-analysis-core skill。原来的项目特异副本不适合作为直接复用模板；现在已去掉外部 DSRCT helper 依赖和 notebook 内重复函数，但真实项目仍需配置样本信息、模型、参考谱系和人工注释。

## Step2 的操作顺序和注释层级

聚类 → marker/表达图 → 可选 CellTypist → 人工分层注释 → 可选恶性证据和人工复核 → 最终注释保存 → 导出 → **split 和子群重聚类**。

| 字段 | 含义与使用方式 |
|---|---|
| `celltypist_predicted_labels` / `celltypist_majority_voting` | 参考模型预测，保留原始结果供人工比较，不直接覆盖最终注释 |
| `lineage` | 一级谱系，按 cluster 完整填写映射 |
| `cell_type` | 主要细胞类型，按 cluster 完整填写；同一已知类型不能归属多个谱系 |
| `cell_subtype` | 更细亚型；尚未细分时保留 Unknown |
| `cell_state` | 与类型正交的功能状态；不确定时保留 Unknown |
| `malignancy_status` | sample × cluster 人工复核的 malignant / non_malignant / uncertain；未启用时不生成正常标签 |

CellTypist 接收本地模型文件和全基因 `normalized_full` 层。多数投票使用当前聚类；输出细胞预测、cluster 预测比例和按样本/cluster 的置信分数摘要。分数为模型原始预测的最大概率，不代表校准后的正确率，也不代表多数投票标签的正确率。模型必须匹配物种、组织和目标细胞范围；本流程不自动下载模型。

恶性识别在 Step2：每个样本内使用可信正常参考谱系，输入匹配基因组版本的坐标表，运行 infercnvpy，检查 CNV 热图和 RNA UMAP，可选补充项目特异程序评分，然后填写 sample × cluster 复核表。表格必须完整覆盖当前对象，包含依据说明及输入签名。无证据保持 uncertain。表达推断 CNV 是辅助证据，不将固定高分位细胞自动标为恶性；参考/坐标要求见 [infercnvpy 官方接口](https://infercnvpy.readthedocs.io/en/latest/generated/infercnvpy.tl.infercnv.html)。

复核文件路径位于读取/复核 cell，可单独重跑，不需要重算 CNV。修改细胞、cluster 或主要类型后旧恶性证据失效。最终 annotation_review 签名覆盖样本、cluster、全部人工层级及已启用的恶性状态/依据；Step3/4 检查相同字段，避免旧签署误用。

最后的 split 用显式 `SPLIT_FILTERS` 选择任意类型/谱系/恶性状态。保留全基因 counts 和 normalized 层，保存 parent 注释与来源，移除父图和有效签署，重新选择 HVG、PCA、neighbors、UMAP、Leiden 和 markers。输出全基因子集及待复核重聚类对象，方便继续细分；子群结果不自动回填父对象。

## 函数评价与本次修复

| 调用范围 | 评价 / 已落实修复 | 仍应注意 |
|---|---|---|
| `read_10x`, `assert_raw_counts`, `validate_sample_metadata` | 可复用输入合同，模板直接调用；保留全基因原始计数 | 样本/患者对应及实验设计需真实 metadata 核实 |
| QC metrics / thresholds / filtering / doublets / ambient | 各自显式 cell，建议阈值供复核 | 可调用不等于肿瘤场景阈值有效；本次合成串跑未覆盖完整 doublet/ambient 算法 |
| normalize / HVG / scale / integration | counts、normalized_full 与建图输入分离，subset 重算 HVG | 缓存重用和 force 参数需随输入变动；Harmony 等整合分支未在本次串跑启用 |
| `cluster_cells`, `find_markers` | 适合可视化和注释探索 | 现有图/PCA 的参数与输入追踪仍可加强；marker 不能替代样本级差异推断 |
| `run_celltypist` | 修复真实 CellTypist 返回表无 conf_score 的接口错误；从 probability_matrix 获取概率；按细胞 ID 严格对齐，支持显式层和聚类投票，隔离表达矩阵 | 当前概率不校准；基因标识映射、模型覆盖与真实准确率仍需项目验证 |
| `apply_annotation_mapping` | notebook 直接调用；层级清楚，不重复实现映射函数 | 人工映射是否符合 marker 仍需检查；Unknown 不强制分配 |
| `run_cnv_analysis`, `apply_malignancy_review` | 复用已有 CNV API，新增公共人工复核 API；检查完整覆盖、重复、状态及依据，验证后才写回 | 表达 CNV 可漏检低 CNV 肿瘤；正常参考、样本划分和正交证据不可省略 |
| `run_malignancy_interpretation`（审查关联函数，模板未作最终分类器） | 修复 Unknown 被子串 nk 命中为正常谱系；未知低证据保持 uncertain；显式不存在的 CNV 字段报错 | 启发式权重/置信度未校准，不能作为通用肿瘤分类器；仍需独立真实数据验证 |
| composition / pseudobulk | 去除 categorical 未使用水平生成的伪样本，拒绝缺失标签；pseudobulk 在库入口检查原始整数非负 counts 和唯一基因 ID | 样本/患者才是推断单位；连续协变量目前聚合路径转为字符串，复杂连续设计需进一步明确和测试 |
| enrichment / module scoring / sample score tests | 使用公共 API，不在 notebook 重写统计；表达层和样本级比较分开 | 基因背景、通路覆盖与小样本不稳定性仍需项目检查 |
| `subset_adata` | 默认 strict=True，拼错 obs 字段报错，避免意外返回全图谱；strict=False 保留旧宽松模式 | 选出很小或单一 cluster 子集时，需调整参数和是否运行 marker 比较 |
| `write_h5ad_safe` | 序列化期间临时处理 sclucid provenance，成功/失败均恢复内存中的原始 namespace | 不承诺底层 AnnData writer 对所有 obs dtype 完全无副作用 |

这次修复集中在可复现的接口、错位/静默回退和状态失效问题，没有把所有可用 API 都塞入 notebook。后续优先完善图和预处理缓存的输入追踪、连续协变量的类型合同，再以有独立标签的真实队列评估注释和恶性判定；配置类对未知参数的处理也值得统一检查。

## 验证及边界

- 直接 API/回归相关测试：162 passed；扩大到预处理、聚类、注释、QC 与读取：195 passed、3 skipped。合计 357 passed、3 skipped，未运行全仓库测试。
- 四本 notebook 的合成数据串跑：55 个 code cells，6 个样本、360 个细胞、300 个基因。实际训练并运行本地合成 CellTypist 模型、运行 infercnvpy、完成恶性人工复核接口、split/HVG/重聚类/marker 和 PyDESeq2。600 条 DE 结果、2 条样本程序比较结果被检查；组成和样本评分做独立重算。
- 未替真实项目执行或写入生物学注释；合成模型只验证接口。上述结果不证明 CellTypist 准确率、恶性识别敏感度或真实项目科学结论。
- notebook 默认输出清空，耗时/依赖项目输入的功能由显式 RUN 开关启用。所有 cell 保持可阅读、可单独重跑。
- 静态 API 清单、检查摘要和合成串跑摘要见同目录 `notebook_review_evidence_20260917/`；可复跑脚本为 `scripts/audit_notebook_api.py` 和 `scripts/smoke_standard_notebooks.py --malignancy --annotation`。
- 主目录 notebook 被现有 gitignore 忽略，本次已更新磁盘文件，但不会自然出现在普通 git diff；未擅自修改该规则。备份在 `.archive/notebook_function_review_20260917/`，更早原项目副本在 `.archive/notebook_api_alignment_20260917/`。
