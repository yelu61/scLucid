# 四个主目录 notebook：通用模板与 scLucid 双向对齐

> 本文记录首次模板化时的状态。后续 Step2 已加入 CellTypist、分层注释、恶性判定及 split；CNV 从 Step4 移至 Step2，cell 数和验证范围已更新。当前状态见 [后续函数复核报告](direct_api_review_and_step2_annotation_20260917.md)。

2026-09-17。按用户确认，将原 DSRCT 项目副本改为通用 scRNA 模板；保留显式参数、逐 cell 执行、即时图表和人工复核。没有改为一键 workflow。原版完整备份在 `.archive/notebook_api_alignment_20260917/`。

## 原来的判断

原版具备输入→QC→预处理→注释→样本级分析的骨架，但不能直接作为通用模板：

- 四本绑定 DSRCT 路径、26 样本/24 患者、DS8201/VAC 分组及临床比较。
- 组成检验、pseudobulk、患者合并、结果指纹依赖仓库外 `dsrct_design.py`；QC/注释签署依赖 `dsrct_qc_annotation.py`。在 scLucid checkout 中无法独立使用。
- 四份 counts 校验和三份 metadata 校验重复；Step4 手动汇总样本分数、清除旧 score 列，另有未调用的复制函数。
- Step1 截取 HVG 后 layers 也被裁剪，Step3 必须重新接回全基因 counts，形成容易误用的数据交接。
- 直接调用的公共 API 名称基本存在；更重要的脱节是外部项目依赖、返回值/数据层语义及未使用已有样本级 API。

## 现在的四本

| Notebook | 内容与公共 API | 手动决策 |
|---|---|---|
| Step1-Data_preprosessing.ipynb | read_10x、QC 指标、阈值建议、逐 capture 双细胞、filter_cells、normalize_data、find_hvgs、select_hvg_sets、scale_data、可选 batch_correction | 物种、原始 counts 来源、QC 阈值与理由、HVG/PC/neighbors、是否整合及最终 representation |
| Step2-Celltype_annotation.ipynb | cluster_cells、find_markers、apply_annotation_mapping、write_h5ad_safe；marker panel 与明确 Unknown 标签 | cluster→cell type mapping、注释复核记录、是否导出大矩阵 |
| Step3-Composition_Pseudobulk_DE.ipynb | compute_celltype_proportion、celltype_proportion_analysis、run_pseudobulk_de、可选 run_enrichment | contrast、独立单位、配对/协变量、coverage、DE 方法、GMT |
| Step4-Optional_Advanced_Analyses.ipynb | run_module_scoring_workflow、summarize_sample_scores、compare_sample_scores、候选基因描述、可选 run_cnv_analysis | 模块/候选基因、评分比较、CNV 坐标与样本内正常参考 |

四本现在共 **78 个 cell，其中 47 个 code cell**，不再定义本地函数。合并了项目专用和重复段落，因此 cell 数量与旧版不同；逐 cell 操作模式保留。
PCA/neighbors/UMAP/dotplot 等继续直接使用 Scanpy；这些是合理的底层调用，不需要为了“全部走 scLucid”再包一层。

## 从 notebook 反向改进库

| 更新 | 原因与实际语义 |
|---|---|
| 新增 `scl.utils.assert_raw_counts` | 全量、分块检查有限/非负/整数；常用稀疏矩阵不 densify。不能用已有抽样启发式 assess_matrix_semantics 无损替代；全零矩阵允许，空矩阵拒绝。不证明输入 provenance。 |
| 新增 `scl.utils.validate_sample_metadata` | 校验 manifest 唯一样本、缺失/空字符串、cell metadata 与 manifest 一致性；支持 QC 后样本子集，不自动修复或猜标签。 |
| 新增 `scl.al.summarize_sample_scores` | 汇总观察到的 sample×celltype、n_cells、eligible 与样本 metadata；非有限 cell score 使对应均值缺失，缺失群体不补零。低覆盖描述值保留，检验前显式置缺失。 |
| 修复 `score_by_gene_sets` 重跑残留 | 新一轮评分前删除本次请求模块的旧输出列；基因缺失/预期后端失败时不沿用上次结果，未请求模块不动。 |

这些是对现有库的增量更新。此前已存在的 compare_sample_scores、严格 doublet failure policy、enrichment/proportion 等工作区改动不计为本次新增。

## 已重新接回的功能

原 Step3 外部 `run_pseudobulk` → 公共 `run_pseudobulk_de`；外部组成检验 → `celltype_proportion_analysis`；
外部模块检验 → `compare_sample_scores`；人工写入 cluster 标签 → `apply_annotation_mapping`。
新版不复制旧项目特有的患者池化、样本排除、疗效定义，也不宣称公共接口等价于原临床设计。
多部位/技术重复在同一 unit×condition 存在多样本时明确暂停，要求先确定池化或建模；不把它们偷偷当独立样本。

保留可选而不默认全跑的能力：ambient、整合、ORA/GSEA、模块、CNV。Trajectory、velocity、通信和 GRN 不是每个标准 scRNA 项目的必需步骤，本轮未增加。
原来针对 custom-HVG backfill 的补丁随 DSRCT 专用 HVG 分支一起留在备份；新版采用公共 Scanpy HVG 路径，不再保留一个无人维护的 notebook 补丁。

## 数据与迭代运行

- `layers['counts']` 始终保留原始全基因 UMI；`layers['normalized_full']` 和 `.X` 为全基因 log1p 表达。
- 仅临时 discovery/HVG 对象缩放并做 PCA；主对象保持全基因。marker、模块和 CNV 不使用整合/缩放表达。
- 每本独立 kernel 可运行，读取同一 `sample_manifest.csv`。Stage checkpoints 在 `data/processed/`。
- 每次运行 setup 生成独立 `results/standard_scrna/stepN/<RUN_ID>/`，并打印路径；关闭某功能不会误读上次结果。
- manifest hash、Step1 preprocessing revision、注释 assignment signature 检查交接；改变 manifest、上游 revision 或注释后需要重建下游。
- QC 和注释各有显式复核 cell。真实模板中没有自动填写 mapping/批准值；合成验证只在测试内存中提供测试值。
- 原 DSRCT 文件已备份；未修改其他研究项目。既有工作区改动和 validation 删除状态保持原样。

## 开始使用

在项目根目录放置 `sample_manifest.csv`：

```csv
sample_id,experimental_unit,condition,batch,capture_id,matrix_path
sample_A,donor_A,control,batch_1,capture_A,data/raw/sample_A/filtered_feature_bc_matrix
```

该行仅说明格式；请填写真实样本。`experimental_unit` 是患者/动物；`capture_id` 是独立捕获。同 capture 的文件拆分不产生新的 capture。
无技术批次差异时 batch 可填一个共同值。输入为 filtered 原始 counts；每样本 h5ad 默认读取 counts layer，10X 使用 read_10x。
在每本 setup 指定 `PROJECT_ROOT`，或环境变量 `SCLUCID_PROJECT_ROOT`。从 Step1 开始逐 cell 运行，按图表与设计修改参数。

Step3 默认只输出描述，填写 CONTRASTS 后显式开启 RUN_INFERENCE；正效应为 `(reference, test)` 的 test−reference。
默认 DESeq2 路径用于无协变量的独立样本；配对/协变量必须明确选用支持的模型。库不将此 DESeq2 路径解释为支持 block/covariates。
门槛 3 个独立单位、20 个细胞等是可调初值，不是普遍充分的科学依据。CNV、模块或富集不能自动推出机制/功能。

## 已运行验证与边界

- 四本 nbformat、全部 code AST、当前 scLucid 公共符号及可静态检查的关键字/Pydantic 字段通过。
- **61 项 targeted tests 通过，1 warning**：完整 counts、manifest、评分重跑、sample summary、已有评分以及严格双细胞失败策略。
- 合成数据：6 个独立样本、360 cells、300 genes；逐 cell 执行四本 **47 个 code cell**。
- 实际跑了 QC/筛选、归一化/HVG/PCA/UMAP、Leiden、marker、测试 mapping/复核、组成检验、**PyDESeq2**、模块评分和样本评分比较。
- DE 得到 **600 行、600 个有限原始 p 值**；模块比较 2 行。没有用“零结果但无异常”冒充推断成功。
- 独立从 checkpoint 重算组成计数和样本分数，核验全基因矩阵保持 300 genes；修改注释后旧签署被拒绝。
- synthetic smoke 跳过实际 doublet 算法、Harmony、ORA/GSEA、CNV；这些分支没有在本轮端到端执行。双细胞严格失败行为另有单元测试。
- 未运行真实研究队列，也未声称真实数据注释正确、科学结论成立或性能提高。模板输出保持清空，未填入合成结果。

可复用检查：

```sh
python scripts/audit_notebook_api.py --check-api --output /tmp/sclucid_notebook_api_audit.json
python scripts/smoke_standard_notebooks.py
python -m pytest tests/utils/test_strict_counts.py tests/utils/test_helpers.py tests/analysis/test_notebook_score_contract.py tests/analysis/test_scoring.py tests/qc/test_doublet_failure_policy.py -q --no-cov
```

Smoke 在新的临时目录生成数据/结果，不执行 notebook 的用户数据路径，不修改 notebook 源码。
本轮 smoke 证据：`/var/folders/1k/_4d1xmz92p9cv5qjbggt1m8c0000gn/T/sclucid-notebook-smoke-w97ku75t/smoke_report.json`（临时文件可能被系统清理）。
主目录 notebooks 仍被现有 `/*.ipynb` 规则忽略；本轮实际修改已写入磁盘，未改变 Git 跟踪政策或提交。
