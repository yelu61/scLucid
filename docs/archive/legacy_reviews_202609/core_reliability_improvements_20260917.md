# 核心分析可靠性与 Tumor 输出边界修复

2026-09-17。承接模块覆盖度审查，优先修复已定位的数值、接口及缓存问题。保留四本 notebook 的逐 cell 模式、Step2 的注释层级与最后 split；未使用 scrna-analysis-core skill，也未重构无关模块。

## 已实现

| 问题 | 现在的行为 | 对现有代码的影响 |
|---|---|---|
| 通讯显著性由随机数生成 | `InteractionAnalyzer.find_significant_interactions` 明确抛出 `NotImplementedError`；描述性 interaction scores 保留 | 旧占位 p 值不能用于推断，不提供静默替代检验 |
| signature 分数差被直接标成疗效 | 新公共入口 `scl.tumor.score_therapy_signatures` 仅返回 `response_score`，记录 exploratory、基因覆盖及表达来源 | 旧 `predict_therapy_response` 为带警告的兼容别名，不再返回 `predicted_response`；成功重算时删除同前缀旧标签 |
| 疗效评分稀疏矩阵形状不正确 / 使用其他对象的缓存 | 统一一维均值；每次按当前细胞重新评分；两组 signature 都须有基因覆盖 | 缺失证据不再当零；ML/hybrid 预测入口在有效验证路径缺失时明确拒绝 |
| pseudobulk 年龄等数值被转换为分类变量 | 聚合保留 dtype；设计秩检查、OLS、GLM、GEE 保留连续变量 | 数值编码的分类变量须转为 category；`block_col` 无论原始编码为何都按分类效应处理 |
| 聚类复用不同表示或已经过期的邻居图 | 检查 use_rep、矩阵存在性/形状，记录表示及细胞索引指纹；后续变动阻断复用 | `ClusteringConfig(recompute_neighbors=True)` 显式重建，保留已记录的 n_neighbors/n_pcs/metric 参数；切换算法的特殊图应按其后端重新构建 |
| 不传 config 时聚类 kwargs 被忽略 | `cluster_cells` 始终应用显式 kwargs | `cluster_cells(adata, use_rep=..., resolution=...)` 现在实际生效 |
| 正常谱系标签兼容性 | `T_cell`、`B-cells`、`NK_cells` 等分隔符统一，使用词边界匹配 | Unknown/RareUnknown 仍不被 nk 子串误识别 |

## 推荐入口与调用方式

QC 的指标、阈值、doublet、ambient 诊断及过滤仍使用已有原子 API；本轮不声称提升了 QC 算法性能，也没有改动实验性 SoupX/DecontX 后端。

Preprocess 使用 `normalize_data` → `find_hvgs`/`select_hvg_sets` → `scale_data` → 显式 PCA/邻居图，批次整合按研究设计决定。Analysis 使用 `cluster_cells`、`find_markers`、`run_celltypist`、人工层级映射、`run_pseudobulk_de`、组成及样本级评分 API。Tumor 当前优先采用 `run_cnv_analysis` 和 `apply_malignancy_review` 的证据复核路径。

```python
# 连续年龄 + 批次分类，原始 counts 作 pseudobulk 输入
adata.obs['age'] = pd.to_numeric(adata.obs['age'], errors='raise')
adata.obs['batch'] = adata.obs['batch'].astype('category')
cfg = scl.al.PseudobulkDEConfig(
    sample_col='sample_id', condition_key='condition',
    contrasts=[('control', 'treated')], layer='counts',
    method='linear_model_logcpm', design_covariates=['age', 'batch'],
    min_samples_per_condition=3,
)
result = scl.al.run_pseudobulk_de(adata, cfg)

# 修改表示/切换整合结果后，明确重建图
scl.al.cluster_cells(adata, use_rep='X_pca', recompute_neighbors=True)

# 探索性评分，不输出治疗有效/无效标签
scores = scl.tumor.score_therapy_signatures(
    adata, therapy_type='immunotherapy', layer='normalized_full',
)
```

## 验证与限制

- 新回归覆盖占位统计禁用、dense/sparse 评分一致性、无依据不产生疗效标签、细胞重排/输入更新、连续/分类协变量、数值 donor 配对、三个协变量模型后端和邻居图失效。
- OLS 条件系数额外用独立构建的设计矩阵及 `numpy.linalg.lstsq` 重算核对。
- 主目录四本 notebook 55 个代码 cell 在合成数据上串跑通过，包含真实 CellTypist、infercnvpy、PyDESeq2 及 split 重聚类；没有代替用户配置真实模型或判定真实恶性细胞。
- 导入的历史邻居图没有过去的输入指纹，首次只能检查 metadata/形状；需要确定其来源时显式重算。这里没有解决全仓库所有 normalization/HVG/integration 缓存路径。
- 非 pseudobulk 的独立 MixedLM 接口不在这次连续协变量修复范围内；复杂随机效应设计仍需单独审查。DESeq2 当前不支持在这个适配接口中加入协变量，已有显式拒绝逻辑保持。
- 本轮停止占位推断并修复已有实现，不构成通讯检验的新方法验证，也不构成疗效模型、克隆进化或恶性分类的真实队列验证。内置治疗 signature 仍是探索性定义，需要癌种、治疗和基因覆盖层面的独立评估。
- 完整最终测试计数和命令保存在 `core_reliability_evidence_20260917/verification.json`。
