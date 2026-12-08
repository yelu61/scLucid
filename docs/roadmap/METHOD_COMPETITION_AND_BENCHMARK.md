# 方法竞争与基准评估契约

日期：2026-12-02。状态：**数值型方法竞争 API、Q13 LIANA 双方法、Q08 decoupler ULM/MLM 和 Q18 冻结二分类预测/评价路径已实现；真实 Q09 双方法示例与 DE null 基准保留为 12 月 1 日证据。尚未形成跨数据集准确性排名或独立科学验收**。

scLucid 的职责是把研究问题转成可复核的分析与反馈。工具的采用情况、维护状态和准确性都应进入选择依据，但不能相互代替。本契约将多方法比较放在会影响研究结论的环节；保留简单基线、所有候选、失败与未定义结果。一个 toy 的高相关、方法间一致或较小 p 值均不能决定默认赢家。

本次核对源码、已有记录和官方/原始资料，并修复、测试 DE 全 null 模拟基准；未运行新的真实项目，未重做其他历史基准。现有 QC/预处理锁定验收合同（`validation/qc_preprocess/acceptance_contract.json`）、指标语义表（`validation/evaluation_semantics.json`）及各模块协议继续有效；本文件不降低或替换其门槛。

## 1. 分开记录五类依据

| 依据 | 最低可核验记录 | 不能据此声称 |
| --- | --- | --- |
| 维护与采用 | 官方仓库/包源、版本或 commit、许可证、检查日期、安装兼容性；采用依据给具体独立论文/公开流程及适用任务 | 星标、下载量、教程出现次数不等于准确性；未系统检索时不写“最流行” |
| API 执行 | 实际后端、输入/输出 hash、全部参数、标准输出/警告、成功与失败、读回与身份检查 | wrapper 存在或 subprocess 返回 0 不等于结果正确 |
| 数值正确性 | 独立公式/实现 oracle、已知构造、单位/分母、容差、缺失及退化输入 | 与同一个后端一致只是提取/封装一致，不是独立生物准确性 |
| 独立准确性 | 未用于选择的患者/数据集、评价真值来源与盲法、冻结方案、逐单位结果及不确定性 | 作者表达标签、先验 marker 保留、同源参考不能自动成为独立真值 |
| 外部泛化 | 新中心/平台/组织/疾病域，明确允许的适配预算、固定测量定义、完整覆盖和失败 | 同数据换 seed、同患者换细胞、单个新队列都不建立普遍优越性 |

候选先按输入、估计对象、监督与输出语义筛选，再查维护与采用依据。每个候选保存 `method_id / official_source / version / checked_at / adoption_evidence / compatibility / limitations`；未知项保留 `NOT_EVALUATED`。网页当前版本不能替代本机实际安装版本与内容指纹。例如 [Slingshot 官方包页](https://www.bioconductor.org/packages/release/bioc/html/slingshot.html)提供发布/维护入口，[Monocle3 官方仓库](https://github.com/cole-trapnell-lab/monocle3)提供实现来源；两者均不构成准确性排行。

## 2. 关键环节的比较单元

下表是**待登记候选池**，不是已全部接入清单。每个实际比较至少登记两个有区别的适用候选与一个简单基线；候选不足时标记覆盖不足，不用不等价模型凑数。方法原生参数可以不同，输入信息与调参机会须有明确预算。不同估计对象必须分开评估。

| 环节 / 目标估计对象 | 候选与保留基线条件 | 预锁定主指标、真值与限制 |
| --- | --- | --- |
| QC：在保留可用细胞的前提下识别损伤/低质量 | 固定阈值、每样本 MAD、自适应/肿瘤保护策略；固定阈值始终作为可解释基线 | 独立显微/盲审质量标签上的损伤召回、可用细胞误删率；按样本、细胞类群、低 RNA 状态分层。高 mt 或少基因不是损伤真值 |
| Doublet：每捕获批次可检测的多细胞事件 | Scrublet、原生 R scDblFinder；简单 QC 风险评分只作诊断基线，不能冒充同等算法 | AUPRC、固定误报率下召回、校准与 unknown 覆盖；区分跨供者/跨物种可检出与同型不可检出事件；所有方法用同一可评价子集 |
| Ambient：污染降低且不损伤本源计数 | 不校正、SoupX、CellBender；无 raw droplets/污染证据时保留不校正并报告适用性不足 | 物种混合/加标等独立污染量、本源信号损失、细胞身份变化；分别保存原始和校正层，不能只看“更干净”的图 |
| 预处理/HVG/整合：保留目标生物差异并控制已声明技术变化 | log1p+HVG 未整合基线；Pearson residual/deviance 表示；Harmony、BBKNN、scVI 等整合候选按输出类型分层；无明确技术批次或批次与生物完全混杂时保留未整合 | 独立身份/状态恢复、稀有群覆盖、批次混合、过校正、下游估计偏移与成本分列；图、embedding、校正表达不能作为相同数据层互换 |
| Q01 身份：固定 ontology 下的标签与拒识 | marker overlap/AUROC 与冻结参考分类器（如 CellTypist）；保留人工可审 marker 基线和 unresolved | donor-equal macro-F1、逐类召回、校准、错误接纳/拒识率；参考标签、蛋白表型和独立盲审分别报告，marker 选择与评估资源隔离 |
| Q02 恶性：给定独立遗传/病理定义的候选识别 | 表达 signature、RNA-CNV、预声明证据组合；单源及 unresolved 为基线 | 有匹配 DNA/病理真值时评价敏感性/特异性；无真值仅做覆盖与矛盾审计。RNA-CNV、上皮身份及多源一致均不自行建立恶性真值 |
| Q03/Q04/Q06：患者级组成或固定状态/基因的条件差异 | 组成比例与 CLR 各有自己的估计对象；同对象比较单位级参数模型与设计合法的置换。DE 比较 replicate-aware pseudobulk NB 模型与预声明 logCPM/voom 类模型；不把 cell-wise 检验当有效复制基线 | 效应偏差、CI 覆盖、raw-p type-I、经验 FDR、功效与可估计率；同计数/样本聚合、contrast、tested universe、协变量和 multiplicity family。不可识别设计直接保留 NA |
| Q05/Q14 程序：发现固定定义并在新单位测量 | NMF、cNMF；二者同属非负分解，须明确而非伪称独立家族。PCA/ICA 仅可作共同重构/表示端点对照，不能把带符号分量等同 usage fraction；已知字典投影是受监督阳性对照 | 模拟已知程序的一对一匹配、usage 恢复；真实数据的 held-out 重构、seed/抽样/患者稳定、覆盖及技术混杂。固定 rank 或等额开发集搜索，不能按临床显著性选 rank |
| Q07 功能解释：指定集合/排名的富集 | 固定集合的超几何检验与适用的置换零模型；排序富集另立估计对象，不作为 ORA 的直接“准确性竞争” | tested universe、集合版本/大小与方向一致；null 校准、已知扰动恢复、覆盖。无选中基因为有效空结果，不自动放宽阈值 |
| Q09 连续结构：给定表示与监督下的顺序/拓扑 | 真实 Monocle3、Slingshot；native kNN/MST 只作几何基线；直线/无结构负对照必须保留 | 顺序、拓扑、分支归属、未定义率和根敏感性分别评价；真实时间、谱系追踪或预声明模拟真值才支持相应准确性，不用曲线存在替代轨迹存在 |
| Q10 克隆与状态 | 在实测克隆身份固定后比较患者内状态汇总与可识别的单位级模型；CNV/表达距离树只作单独 proxy 基线 | 克隆标签来源、患者内命名空间、访视分母、配对覆盖；缺访视不填 0。没有可比克隆角色时不构造跨患者效应；频率上升不等于选择证据 |
| Q08/Q11/Q12/Q13 网络、共变与空间关系 | 各估计对象分别比较：简单单位级关联与条件调整；空间半径/kNN 图与合法置换；配体受体或调控候选使用两个预声明方法/资源配置和表达匹配 null | 患者/section 支持、null 误报、外部扰动/接触证据、资源覆盖和 seed 稳定。资源更换与算法更换分开；共表达、邻近或方法一致不等于调控/通信真值 |
| Q15/Q16/Q17/Q18 靶点、扰动与结局 | 靶点证据规则与外部固定模型分开；扰动须无变化/均值基线及真实适用预测模型；结局按同一连续/二元/生存端点比较简单模型与预声明挑战模型 | 扰动恢复和适用域；结局校准/预测误差及区分度，含删失/时序规则。关联系数不是预测性能；无可用模型、权重或独立结局时为 BLOCKED，不把签名得分包装成 Q16 |

候选依据与方法边界：Scrublet 官方实现要求未归一化 UMI，并建议按捕获样本分别处理；[作者说明](https://github.com/swolock/scrublet)与 [scDblFinder 官方包页](https://bioconductor.org/packages/release/bioc/html/scDblFinder.html)可作为接入入口。[SoupX](https://github.com/constantAmateur/SoupX)、[CellBender 官方用法](https://cellbender.readthedocs.io/en/latest/usage/index.html)、[CellTypist 官方入口](https://www.celltypist.org/)及 [cNMF 作者实现](https://github.com/dylkot/cNMF)仅支持上述候选定义，不预先支持其优胜。

整合的批次去除、生物保留和成本应分别报告，可参考 [scIB 原始研究](https://www.nature.com/articles/s41592-021-01336-8)的多目标设计，不能照搬其历史排名。样本级 DE 的模拟与多重复设计参考 [muscat 原始研究](https://www.nature.com/articles/s41467-020-19894-4)及 [Squair 等的 false-discovery 研究](https://www.nature.com/articles/s41467-021-25960-2)；这些是设计依据，不替代本版本、本任务的检验。

### 2.1 当前官方来源与采用证据登记

下表于 2026-12-01 核验。网页只支持所列的维护/集成事实；未统计使用份额、下载排名或跨研究优胜率。`已公开`不等于本机安装成功，`被集成/比较`也不等于适合当前组织、测量层或研究问题。发布页可能有缓存且各渠道版本不同，实际 run 必须绑定本机版本和字节身份。

| 环节与候选 | 可核验的维护/采用依据 | 本轮不能据此推出的结论与下一评价 |
| --- | --- | --- |
| Doublet：Scrublet / scDblFinder | [Scrublet 作者仓库](https://github.com/swolock/scrublet)保留原始方法与样本内处理说明；[Scanpy 官方 API](https://scanpy.readthedocs.io/en/stable/api/generated/scanpy.pp.scrublet.html)表明其被公开集成。scDblFinder 的 [Bioconductor 发布页](https://bioconductor.org/packages/release/bioc/html/scDblFinder.html)列维护者、源包、检查入口与下游依赖 | 这是具体集成/分发依据，不是“最流行”。同型 doublet 的真值缺口仍在；按捕获样本评估 AUPRC、误删与覆盖，不以平台整合度选赢家 |
| Ambient：SoupX / CellBender / 不校正 | [SoupX 作者说明](https://github.com/constantAmateur/SoupX)区分 CRAN 稳定路线与开发分支，自动污染估计需要 clusters；[CellBender 官方用法](https://cellbender.readthedocs.io/en/latest/usage/index.html)明确 raw droplets 输入及空液滴背景适用性 | 两者独立采用规模本轮未评估。缺原始液滴时标记适用性不足；共享污染真值、监督预算及原生信号损失指标，保留不校正 |
| 表示/整合：未整合 / Harmony / scVI | [Harmony 作者实现](https://github.com/immunogenomics/harmony)、[scvi-tools 官方文档](https://docs.scvi-tools.org/en/stable/)提供接入与维护入口；[scIB 作者基准代码](https://github.com/YosefLab/scib)确实列入二者及 BBKNN 等候选 | scIB 列出的是当时具体版本，是历史比较采用证据。当前版本需重新检查批次去除、生物保留、稀有状态、成本和端点偏差；本轮未安装或重跑这些候选 |
| Q01：marker/AUROC / 冻结 CellTypist 参考 | [CellTypist 作者实现](https://github.com/Teichlab/celltypist)提供代码、参考模型、输入归一化约束与可选 majority voting；scLucid 自有 marker 路线见下方历史记录 | 模型下载页和作者示例不是独立肿瘤准确性证据。未知类拒识、donor-equal F1、参考重叠及归一化/物种覆盖必须另评；独立采用量未评估 |
| Q04：Welch/logCPM 基线 / edgeR NB-QL / limma-voom | [edgeR](https://www.bioconductor.org/packages/release/bioc/html/edgeR.html)与 [limma](https://www.bioconductor.org/packages/release/bioc/html/limma.html)发布页有维护者、版本与源码；[muscat 官方包](https://www.bioconductor.org/packages/release/bioc/html/muscat.html)实际导入二者，是多样本单细胞流程采用依据 | 本轮修复只执行固定 `welch_logcpm`，未新增 edgeR/voom 后端、未声称三方法已比较。下一比较需同计数聚合/设计/对比，null FDR、混合备择功效、效应偏差和 CI 覆盖各自报告 |
| Q05/Q14：NMF / cNMF | [scikit-learn NMF 文档](https://scikit-learn.org/stable/modules/generated/sklearn.decomposition.NMF.html)提供参数/求解器合同；[cNMF 作者实现](https://github.com/dylkot/cNMF)有兼容性与内存改动记录、共识及投影接口 | 维护记录不证明程序生物正确；NMF/cNMF 同属非负分解。外部采用规模未评估，需固定 rank/预算下的已知程序恢复、独立患者测量与 seed 稳定 |
| Q09：Monocle3 / Slingshot | [Monocle3 作者仓库](https://github.com/cole-trapnell-lab/monocle3)与 [root 教程](https://cole-trapnell-lab.github.io/monocle3/docs/trajectories/)可追溯实现；[Slingshot 官方包页](https://www.bioconductor.org/packages/release/bioc/html/slingshot.html)有维护/检查入口，列出 tradeSeq 等导入者 | 后者是可核验的生态采用，不能推导准确性排名。当前合成 probe 不支持普遍优胜；共同监督、null、断开覆盖与独立时间/谱系真值仍须评估 |

其余候选先保留第 2 节的估计对象与进入条件，不凭名称补齐“已采用/已验证”。特别是 Q02 无匹配 DNA/病理、Q16 无适用模型/权重、Q17 无合法时序与未触碰结局时，不具备科学准确性评比条件。本轮复查 scIB/muscat 的出版社正文遇到访问限制，维护与集成事实直接依据上表作者代码和官方包元数据，不用受阻正文扩展结论。

## 3. 一个可以执行和审计的 comparison specification

以下为完整 benchmark 的设计要求，不应逐字段当作已实现的 API schema。
当前公共 `method-competition-v0.1` 已落实有界数值比较：候选与参考冻结、独立
run、共享缓存、失败保留、全部分量与单位分母、无重拟合评价和单独封存。
精确字段及使用方式见[实现合同](METHOD_COMPETITION_IMPLEMENTATION.md)与
[Research API](../api/research.md)。数据集拆分搜索、统计不确定性、分类/生存/拓扑
端点和自动选择并未随此 API 完成；本版始终 `selection_status=not_performed`。

| 字段组 | 必须冻结的内容 |
| --- | --- |
| `question` | R/Q IDs、问题、目标人群、estimand、单位、预期用途、允许 claim 与错误成本 |
| `inputs` | 文件/资源内容 hash、cell/gene IDs、层与计数语义、纳入规则、分母、物种/assay、单位和数据来源映射；原数据不可修改 |
| `candidates` | 方法/后端/源码 hash、完整有效参数、明确禁用项、输出语义、适用性、简单 baseline；预声明 `not_applicable` 的理由 |
| `supervision` | 每方法可见的标签、参考、marker、root 区域、cluster/endpoint、训练权重与人工修订预算；共同表示比较与端到端流程比较分开 |
| `splits` | development / selection-validation / untouched-test / external-transfer 的 dataset 与 patient IDs；重复访视、样本、细胞和衍生资源随患者分组；跨公开数据集查重复患者/来源 |
| `search` | 候选参数网格、调参次数/计算预算、seeds、停止规则、失败重试策略；默认配置与等预算调优各有结果，不使用测试集挑参数或 seed |
| `endpoints` | 每项指标公式/版本、方向、单位和分母、主次顺序、阈值/容差、CI、multiplicity；真值角色、可评价集合及缺失处理 |
| `controls` | 数值 oracle、正/负对照、无信号/null、退化与低覆盖、表示/根/资源敏感性；每个 null 明确其保留的依赖结构 |
| `costs` | 硬件、CPU/GPU/线程、wall time、峰值 RSS、磁盘与中间产物、冷启动/热缓存、数据规模、超时/OOM；不拿不同硬件或缓存状态直接排名 |
| `decision` | 先满足硬约束，再依据冻结的主指标/非劣界与成本选择；允许 Pareto 集合、并列、保留 baseline 或无法选择；决定仅基于开发/选择集 |

数据分割先于任何使用监督信息的筛选、HVG、缩放拟合、参考训练、程序发现与阈值校准。投影/归一化若可冻结，应只在训练侧拟合后应用；必须联合拟合的转导方法单列 `transductive`，不可声称未见测试输入。外部转移中的允许重拟合/域适配应事先登记，并分别评价零适配与允许适配情景。

监督预算不必强行把不同模型改成同一算法。若 Slingshot 接受外部 clusters、另一方法自己聚类，则应如实记录信息差异，分设“同监督条件”和“原生端到端条件”；无法等价时不产生统一胜负。用于决定 root、rank、marker 或聚类参数的 truth 不再独立用于确认同一端点。

所有原始结果用完整长表保存：`dataset_id, unit_id, split, candidate_id, config_id, seed, endpoint, estimate, uncertainty, numerator, denominator, status, reason, source_run_id`。仅同一冻结比较单位可配对；患者等权汇总并按患者/数据集量化不确定性，不能用细胞数、seed 数或访视数冒充独立 n。保留每个失败组合；`failed / not_applicable / non_estimable / no_selected_genes / unavailable_truth` 不混为 0，不只在成功交集上给总分。

null 与稳定性有独立端点：重复 seed 表示计算稳定，患者留出表示采样敏感性，二者都不是真值。DE 至少跨独立模拟重复估计 `E[V / max(R, 1)]`；全 null 时这是 `Pr(R > 0)`，不是一次分析中 BH 显著基因比例应该等于 0.05。raw-p type-I、功效与 CI 覆盖另计。置换必须遵守患者配对/分层等交换性；空间在合法 section 内，不能把 pooled cells 的置换声称为患者检验。

选择集与最终评价隔离：先保存 `selection_decision.json`，再一次性执行冻结测试。测试失败应缩窄 claim；若据其修改方法、资源、阈值或 default，原测试转为开发证据，新的独立声明需要新的未触碰评价资源。**禁止自动选最小 p、最大显著基因数、最符合预期方向或最接近其他方法的结果**；一致性只作稳健性诊断。

## 4. 当前仓库覆盖：存在、历史执行、当前验证分别记

本次检查时间为 2026-12-01。证据索引（`validation/evidence_run_index.json`）最后更新于 2026-11-11：19 个登记项中，12 个所指产物本次可读且与登记的 `artifact_sha256` 相符，7 个所指产物缺失。这里只验证登记文件的内容绑定，没有重跑其算法、核验所有传递输入或将其升级为当前源码 PASS。缺失项主要指向 `validation_outputs/current/`；不能从索引里的 metric snapshot 重建 PASS。数据资源角色另见 dataset registry（`validation/dataset_evidence_registry.json`）。

| 阶段 | 已有真实入口/记录 | 本次可支持的覆盖与缺口 |
| --- | --- | --- |
| QC | threshold（`validation/qc/run_threshold_benchmark.py`）、controlled contract（`validation/qc/run_controlled_qc_contract_benchmark.py`）、Kang doublet（`validation/qc/run_doublet_evidence_benchmark.py`）、HGMM ambient（`validation/qc/run_hgmm_ambient_truth_benchmark.py`）、完整报告器（`validation/qc/build_full_qc_validation_report.py`） | 已有阈值/保留、doublet、ambient 与受控契约入口。索引仍保留 Kang 开发集 REVIEW 和损伤召回为 0 的 FAIL；HGMM 等历史产物缺失。脚本存在不建立当前执行或独立性能 |
| 预处理 | layer contract（`validation/preprocess/run_layer_contract_benchmark.py`）、mixology（`validation/preprocess/run_mixology_preprocess_benchmark.py`）、graph stability（`validation/preprocess/run_graph_stability_benchmark.py`）、batch diagnostic（`validation/preprocess/run_batch_correction_diagnostic_benchmark.py`） | mixology 源含 log1p/Pearson/deviance 候选、协议留出和整合多目标；不是肿瘤/真实项目普遍优胜。已有工程与受控选择记录，仍有规模 FAIL/BLOCKED；本次未重跑 |
| Q01 注释 | public benchmark（`validation/analysis/run_public_annotation_benchmark.py`）、multidonor benchmark（`validation/analysis/run_multidonor_annotation_benchmark.py`）、[独立冻结](../assets/annotation_validation/consensus_independent/validation_freeze.json)、[独立 run record](../assets/annotation_validation/consensus_independent/run_record.json)、[Hao record](../assets/annotation_validation/hao_multidonor/run_record.json) | 保存 marker/层级/拒识、donor-equal、蛋白参考与独立 Kotliarov 记录。作者多模态标签是 silver reference；蛋白门控只覆盖所定义表型。冻结源码与当前源码有差异，不能把历史 verification 当本版 replay；`manual_review_passed=false` 保留 |
| Q03/Q04/Q06 推断 | inference contract（`validation/analysis/run_inference_contract_benchmark.py`）、Q1 estimator oracle（`validation/analysis/check_q1_estimators.py`）、DE null benchmark（`validation/analysis/run_pseudobulk_de_type1_error_benchmark.py`）、当前 DE 实现（`src/scLucid/analysis/differential_expression/de_core.py`） | 单位/配对与数值参考入口存在。DE null 本轮改读规范 `pvals_adj`，严格检查缺列，修正跨重复 FDR 估计并保留失败/NA；见 4.2。纠正早先盘点：当前 Welch 后端其实仍提供 `padj` 兼容别名，旧代码并非必然因列名崩溃。旧 pseudobulk 索引仅为 CONTRACT_PASS_NOT_PERFORMANCE 且产物缺失，与新合成基准分开 |
| Q05/Q14 程序 | NMF/cNMF joint/meta（`validation/tumor/validate_joint_meta_programs.py`）、handoff（`validation/tumor/validate_program_handoff.py`）、stability（`validation/tumor/validate_program_stability.py`）、N5 record（`validation_outputs/nmf_n5_20261014/acceptance.json`）、N5 stability record（`validation_outputs/nmf_n5_stability_20261014/acceptance.json`） | 真实方法、固定基因/抽样/rank、投影、匹配与失败记录已覆盖；记录明确 `biological_validation=NOT_ESTABLISHED`，稳定性记录也未建立 general_stability。本次只读，不把既有两项目复用升级为独立性能或现版重放 |
| Q09 轨迹 | Monocle3 probe（`validation_outputs/work/research_trajectory_workflow_20261201/backend_probe/probe_summary.json`）、Slingshot probe（`validation_outputs/work/research_trajectory_workflow_20261201/slingshot_probe/REPORT.md`）、真实后端适配器（`src/scLucid/research/trajectory_adapters.py`）、native MST contract tests（`tests/tools/test_pymonocle3_contract.py`） | 真实 R 后端的合成执行、原生对象回读、根映射、seed、NA 与失败证据；`monocle3_trajectory` / `slingshot_trajectory` 已注册，最终源码绑定的共同表示示例已完成 8 次运行，126 个输出端口和 14 个原生模型经公开 reader 核验；详见 `validation_outputs/work/research_trajectory_workflow_20261201/verification.json`。尚无同监督预算、独立患者真值上的多方法准确性基准 |
| 其他 Q | 当前 catalog（`src/scLucid/research/catalog.py`）、spatial contracts（`tests/research/test_spatial_adapter.py`）、outcome contracts（`tests/analysis/test_outcomes.py`） | 按实际功能分别记录执行/数值证据。不能由这些测试推断空间组织、临床结局、扰动预测等整体准确性；缺模型/资源/真值的路线不得计算赢家 |

本表链接到 `validation_outputs/` 的是本地、带日期的证据目录，可能不随公开文档发布；缺失时应显示证据不可用，不能改写成已验证。

当前 [research API](../api/research.md)登记 36 个有界适配器、17 个 Q families。该数字描述可调用范围，不表示 36 种独立科学验证。数值型竞争 API 复用这些适配器；Q18 专属二分类评价另有分母、校准、阈值和不确定性合同。

### Q18 工具选择与基准边界（2026-12-02）

冻结 logistic 预测使用本机 SciPy 1.16.3 的 expit；二分类指标使用本机
scikit-learn 1.7.2。选择依据是明确可查的
[预测指标实现](https://scikit-learn.org/1.7/modules/model_evaluation.html)、
[概率校准说明](https://scikit-learn.org/1.7/modules/calibration.html)和
[数据泄漏约束](https://scikit-learn.org/1.7/common_pitfalls.html)。采用份额与“最流行”
排名未评估；官方实现、合成数值正确和特定临床用途的准确性分别记录。

示例预先保存固定发生率基线与固定双特征 logistic 候选、阈值/分箱及其敏感性
变体。8 个独立的合成开发单位仅估计 3/8 发生率；16 个评价单位保留缺失与
低覆盖，两个候选均为同一 13 个匹配单位。通用 competition 先比较冻结概率表，
专属 Q18 再报告 AUC、average precision、Brier、log loss、完整校准分箱和阈值
计数。所有评估参数先固定；不以评价标签选择模型、阈值、缺失处理或系数。

患者 iid bootstrap 对模型/基线/结局共用抽样索引，报告 model−baseline 差值、
逐指标未定义重复及有效次数。区间以已冻结模型为条件，不包含开发不确定性。
给预测增加评价步骤、单改阈值或单改结局均应复用原预测；原始记录不能被覆盖。
这验证算术、反泄漏接线与运行管理，不是临床基准，也不自动产生赢家。
连续、生存、泛化和跨队列科学评估仍需各自的未触碰数据、删失/时序合同和评价器。

### Q08 工具选择与基准边界（2026-12-02）

Q08 新分支选择真实 **decoupler 2.1.6 ULM/MLM**，在同一份固定 signed
TF–target prior、同一完整基因背景和 sample × population mean-log1p
expression 上分别执行。它补充的是先验调控活性估计，不是 de novo GRN，
也不自动升级既有 pySCENIC wrapper 的验证状态。

选择依据是 [decoupleR 原论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC9710656/)
中的多方法/多资源比较与实际可用的官方实现，以及
[单细胞扰动基准](https://link.springer.com/article/10.1186/s13059-020-1949-z)
对资源和覆盖影响的证据。它们支持纳入候选，不证明本地数据上谁更准确，
也没有提供可据此声称的“最流行”排名。新版本必须重新核验实现契约；
工具版本、先验版本与维护信息共同记录，不能只保留算法名。

| 检验层次 | 本分支的做法 | 不能据此声称 |
|---|---|---|
| 数值与实现 | 独立 arithmetic mean、OLS/t 与 BH 核对；实际原生调用；恒定谱、共线/自由度、基因背景和输入不变性检查 | TF 生物学真值或因果性 |
| 两方法执行 | 共用冻结 profile/prior，多个非共线 TF；完整保留缺失样本、空样本、低覆盖 TF 和失败；预声明阈值修订与缓存复用 | 两方法一致即正确；单 TF 的退化相同模型足以支持竞争 |
| 独立科学基准 | 需要冻结的 TF perturbation 数据、匹配对照、方向、独立重复及未触碰评估单位 | 用 TF 自身表达或 prior 中的边充当独立真值 |

这里的 `score(mean(log_expression))` 与 `mean(score(cell))`，以及官方
[pseudobulk → DE statistic → ULM 示例](https://decoupler.scverse.org/en/stable/notebooks/scell/rna_psbk.html)
是不同估计对象。原生 ULM 的 BH 范围是同一 profile 中本次可拟合 TF；
2.1.6 的 MLM 第二返回值实际未调整。两者都不能直接当作患者间差异显著性。
需要患者级状态比较时，宽分数表另行进入明确 unit/pairing 的 Q06 比较。

[CollecTRI 论文](https://academic.oup.com/nar/article/51/20/10934/7318114)
说明了知识先验和扰动恢复评估的价值，也存在研究充分 TF/targets 更多的选择
偏倚，以及未直接扰动 TF 作为阴性时的间接/off-target 限制。本地示例只用
明确标注的 synthetic prior，不下载、捆绑或声称使用了 CollecTRI。
每个 TF 保留 prior/measured target 分母及正负覆盖。

当前通用数值 competition 每个 observation 只承载一个 reference target。
因此不同 TF 的真实活性不能借用同一个真值，也不能将 TF 展平成行再池化排名。
本例 truth 全部 unavailable，所有准确性指标保留 NA，且不选择 winner。
将来的 TF-specific 科学评估需分别声明 target，或先实现对应的类型化评估契约。

### Q10 工具选择与基准边界（2026-12-02）

本轮 Q10 的对象是固定实测克隆标签与分类状态，使用实际安装的 SciPy 1.16.3：
[Cramer's V](https://docs.scipy.org/doc/scipy-1.16.2/reference/generated/scipy.stats.contingency.association.html)
描述样本内标签关联；[Jensen–Shannon distance](https://docs.scipy.org/doc/scipy-1.16.2/reference/generated/scipy.spatial.distance.jensenshannon.html)
描述同单位指定样本对的克隆内状态分布差异。链接为 1.16.2 的接口说明，执行和
版本证据以本机 1.16.3 为准。两者估计对象不同，不构造彼此的“准确性排名”。
独立计数、列联表公式和熵公式可验证数值实现；未知克隆/状态、无克隆观测和缺失
样本分别保留，不能由合成极端值升级为真实克隆与状态的科学有效性。

[CoSpar 的 clonal fate coupling](https://cospar.readthedocs.io/en/stable/cospar.tl.fate_coupling.html)
提供不同来源/归一化的命运耦合，
[原始研究](https://www.nature.com/articles/s41587-022-01209-1)对应特定谱系追踪设计。
[Cassiopeia](https://link.springer.com/article/10.1186/s13059-020-02000-8)
处理可遗传编辑字符的谱系重建。这些公开方法有各自的输入与估计对象，本机尚未
安装，当前 Q10 不声明完成其适配或性能验证。工具知名度、安装状态和生物学
准确性分别记录；需要共享测量对象、监督预算和独立真值后才能进入方法竞争。

### 4.0 Q13 真实工具执行与评价边界（2026-12-02）

`tools.run_liana_sample_interactions` 和 Q13 适配器逐样本运行本机 LIANA
**1.7.1** 中的 CellPhoneDB、Connectome 实现。选择依据是可核验的实际后端与
[LIANA 方法/资源比较研究](https://www.nature.com/articles/s41467-022-30755-0)、
[LIANA+ 原始研究](https://www.nature.com/articles/s41556-024-01469-w)中的方法覆盖，
不据此宣称两者最流行或最准确。原始 CLI、LIANA 实现和本地 Python CellChat
原型分别记录；它们不共享已经完成验证的声明。

两方法冻结同一表达层、资源、样本/患者名册和群体；保留完整配对分母和原生结果。
CPDB 的均值与 Connectome 的表达乘积是不同量纲，不能直接用差值裁定优劣。
前者原生置换 P、后者有符号特异性分数分别保留，不汇总成患者 P。当前版本
`return_all_lrs=True` 的复合物问题经本地探针实测；接入使用原生合格结果，
自己建立完整覆盖表。独立均值/乘积及置换 oracle 保护数值提取，但不验证通讯真值。

公开示例 `examples/02_key_api/research_liana.py` 包含 48 细胞、6 样本、5 独立单位，
保留重复标本、缺失群、缺失样本、空样本、缺失和零表达亚基。所有 60 个参考观测
明确为 `unavailable`；评价保留每方法×单位的完整分母，准确性全部 NA。
重复运行复用两个候选；预声明的单方法覆盖调整只重算受影响候选。
后端源码/资源和运行环境在首个候选前冻结，并与实际返回 run 绑定；方法执行后
恢复原工具文件也不能掩盖实际使用过不同后端的记录。历史读取不要求当前安装工具。

证据存于 `validation_outputs/work/liana_q13_workflow_20261202/`；
独立扰动/接触参考、表达匹配 null 校准、跨患者/数据集准确性与流行性定量调查
尚未完成。没有生物学赢家，`scientific_validation=NOT_EVALUATED`。

### 4.1 历史索引的当前可用性勘误

2026-12-01 重新检查原索引全部 19 项：12 项 `PRESENT_HASH_MATCH`、7 项 `MISSING`、0 项 `HASH_MISMATCH`。下列状态是本地可用性，不改写 2026-11-11 的历史统计结论，也不把缺失自动变成算法 FAIL。原索引、原路径和历史产物均保留；共享索引的原 `status` 仍只能解释为当时状态，当前复用须同时通过可用性/内容校验。

| dataset / endpoint | 历史状态 | 当前可用性 | 原登记路径 |
| --- | --- | --- | --- |
| `scmixology_gse118767 / pp_integration_pareto` | PASS_BASELINE | MISSING | `validation_outputs/current/preprocess_mixology/mixology_preprocess_benchmark.json` |
| `emtab2600_microscopy_quality / qc_cell_calling` | BLOCKED | MISSING | `validation_outputs/current/qc_emtab2600/cell_calling_damage_truth_evaluation.json` |
| `tenx_hgmm_6k / qc_ambient_correction` | FAIL | MISSING | `validation_outputs/current/qc_hgmm/hgmm_ambient_truth_benchmark.json` |
| `tenx_hgmm_6k / qc_doublet_calibration` | PASS | MISSING | `validation_outputs/current/qc_hgmm/hgmm_doublet_truth_benchmark.json` |
| `kang2018_pbmc / an_pseudobulk_de` | CONTRACT_PASS_NOT_PERFORMANCE | MISSING | `validation_outputs/current/analysis_inference/analysis_inference_evidence_manifest.json` |
| `lin2020_pdac / qc_selector_superiority` | BLOCKED | MISSING | `validation_outputs/current/qc_locked/locked_qc_acceptance.json` |
| `real_project_panel / pp_selector_regret` | BLOCKED | MISSING | `validation_outputs/current/real_project_ux/real_project_ux_acceptance.json` |

缺失的 `current/` 路径不能直接改指相似文件或以新结果覆盖其旧 hash。恢复必须找到同一登记 SHA256 的原件，或登记独立的新 run；二者均不能自动恢复“当前源码已验证”的声明。

### 4.2 已修复的 DE 全 null 基准

脚本（`validation/analysis/run_pseudobulk_de_type1_error_benchmark.py`）保留固定 `welch_logcpm` 路线，显式读取整数 `counts`、以 `sample` 为独立单位、ctrl/treat 各一半样本，关闭 cell-level fallback。默认 100 个独立模拟，seed 为基础 seed 加重复编号；每次保留完整返回基因表、实际 tested 分母、不可估计数、原始 p/q 与设计审计。模拟仍为 iid Poisson(2)，没有患者随机效应、批次、混合备择或真实肿瘤异质性。

| 输出指标 | 精确定义 | 报告与限制 |
| --- | --- | --- |
| `mean_raw_p_type1_error` | 各重复中 `pvals <= alpha` 的比例，再对重复等权平均 | 原始 p 值零假设误报率；Monte Carlo SE 按独立重复计算，不把相关基因当独立试验 |
| `mean_bh_rejection_fraction` | 各重复中 `pvals_adj <= alpha` 的比例，再对重复等权平均 | 描述 BH 显著基因占比，**不是 FDR** |
| `empirical_fdr` | 全 null 下每重复 `FDP = I(R > 0)`，再对全部计划重复取均值 | 同时报告 95% Clopper–Pearson Monte Carlo 区间；0 次拒绝仍有非零上界，保守结果不因低于 0.03 而判错 |

规范 p/q 必须具有相同有限值支持；NaN 不进入 tested 分母但保留行和计数。缺规范列、非法概率或重复基因明确记为执行失败；没有有限检验为 `non_estimable`。任何计划重复失败/不可估计时，整个计划的主指标保留 NA，状态 `incomplete`，不偷偷换成成功子集分母。CLI 同时返回非零退出码。未受影响重复和失败原因全部保留；不自动改 seed、样本量、alpha 或方法直到结果好看。

输出 `pseudobulk_de_null_results.tsv`、`pseudobulk_de_null_replicates.tsv`、`pseudobulk_de_fdr_summary.tsv` 与 `pseudobulk_de_null_audit.json`。审计包含全参数、模拟假设、每次 design、包版本、关键源文件和产物 hash。目标目录必须新建或为空；不会覆盖旧基准。可复现命令（先选择新的目录）：

```bash
PYTHONPATH=src python validation/analysis/run_pseudobulk_de_type1_error_benchmark.py \
  --output-dir validation_outputs/work/de_null_benchmark_repair_20261201_v1 \
  --n-replicates 100 --n-genes 500 --n-samples 6 --n-cells 600 --alpha 0.05 --seed 42
```

专门回归（`tests/analysis/test_pseudobulk_de_type1_error_benchmark.py`）使用独立手算 oracle 区分 FDR、BH 占比与 raw-p 误报率，并覆盖真实 DE、同 seed 重放、历史不变、缺列、失败和 NaN。工程检查通过不能改变 `scientific_validation=NOT_EVALUATED`；这个 null 面板不估计功效、效应偏差或 CI 覆盖，也未建立 edgeR/voom 与 Welch 的性能次序。

本轮按上述预定参数实际完成 100/100 个模拟、50,000 个基因检验：审计（`validation_outputs/work/de_null_benchmark_repair_20261201_v1/pseudobulk_de_null_audit.json`）与 指标表（`validation_outputs/work/de_null_benchmark_repair_20261201_v1/pseudobulk_de_fdr_summary.tsv`）记录经验 FDR 为 5/100 = 0.05，95% Monte Carlo 区间约 `[0.0164, 0.1128]`；raw-p 误报率均值 0.0359，BH 拒绝比例均值 0.0001。FDR 点估计碰巧等于 alpha 不建立校准通过，其区间仍宽；这里只确认新估计对象可执行、三种量不再混淆，仍无独立准确性结论。

## 5. Q09：已观察到的公平性与反例

本机记录的版本是 Monocle3 **1.4.27** 与 Slingshot **2.20.0**；以各 probe 的实际软件清单为准，不以当前在线教程的版本替换。2026-12-01 核对的 [Bioconductor 发布页](https://bioconductor.org/packages/release/bioc/html/slingshot.html)标示 Slingshot 2.22.0；本轮未升级本机后端，2.20.0 的执行证据不自动覆盖新版本。

1. Monocle3 根映射（`validation_outputs/work/research_trajectory_workflow_20261201/backend_probe/final_baseline/roots.json`）实际为请求 `c000001` → principal node `Y_1` → 有效 anchor cell `c000003`；断开图记录（`validation_outputs/work/research_trajectory_workflow_20261201/backend_probe/edge_cases_native/summary.json`）保留未从根可达的细胞。Slingshot 的 start cluster 与 Monocle3 根细胞/图映射不是数学等价约束；共同 root **区域**的来源和全部 IDs 必须先冻结，方法原生映射分别记录。官方 [Monocle3 rooting 说明](https://cole-trapnell-lab.github.io/monocle3/docs/trajectories/)与 [Slingshot 教程](https://bioconductor.org/packages/release/bioc/vignettes/slingshot/inst/doc/vignette.html)支持这种区别。
2. Slingshot 的线性/分支 probe 使用植入结构定义的 clusters 和端点。高顺序相关仅支持这些监督条件下的简单几何恢复。其 input guard probe（`validation_outputs/work/research_trajectory_workflow_20261201/slingshot_probe/input_guard_probe.json`）还记录了不存在起点被原生后端静默替代，以及具名 cluster 向量仍按位置使用。接入层必须先按 ID 对齐并拒绝未知根，不能把原生“返回结果”视为请求已被遵守。
3. `null_cloud` 随机云与随机分群仍返回曲线，退化坐标则失败。无警告、有限伪时间和曲线形状均不是轨迹存在证据；未暴露的迭代数/收敛状态保持 NA。完整 cell×lineage 权重与 NA 不能平均成单一时间，也不能把原生权重当分支后验概率。
4. 下一共同基准必须预锁定线性、分支、断开、无结构与退化面板；先给全部输入上的覆盖/失败，再给预定义可比路径上的顺序与交集分母。分别做共同表示和端到端流程，不从本轮 toy 自动设置默认方法。

[Saelens 等 2019 原始比较](https://www.nature.com/articles/s41587-019-0071-9)按顺序、拓扑、可扩展性和可用性比较当时的方法，支持“依任务选择”的设计；其历史版本、输入与监督不能给当前 Monocle3/Slingshot 排名。本次已核验可读摘要，出版社正文访问受限，未以受阻正文推导额外结论。

## 6. 接入顺序与 R→Q→R 反馈

1. **先冻结比较而非默认赢家。** 从 R 的问题与允许 claim 选择上表的一个可识别端点，登记适用方法、监督预算和独立数据角色；研究设定/真值不足时输出具体缺口，不自动放宽问题。
2. **复用现有执行与缓存。** Adapter（`src/scLucid/research/adapters.py`）的 `environment_probe(parameters)`、workflow（`src/scLucid/research/workflow.py`）的任务级外部身份与 源码闭包（`src/scLucid/research/runner.py`）中的 `.R/.r` 内容 hash 已提供身份边界。每候选必须绑定固定 resource/后端与全参数；版本同名不等于安装内容相同。无 probe 的纯 Python 路线维持原有合同。
3. **候选失败不能让比较表只剩成功者。** 当前 DAG 遇失败会停止该次 run；已实现的竞争驱动将各候选作为独立 run，收集包括 FAILED 的不可变记录，继续其余候选，再评价。这不改变单个 DAG 遇失败停止的行为。原生目录产物、警告、失败、NA 和输入 hash 全部保留。
4. **新增比较 API 的最小边界（提案）。** `plan_method_competition(spec)`只校验声明；`run_method_candidates(spec, store)`逐候选执行；`evaluate_method_candidates(run_refs, frozen_spec)`只读取输出、truth 和完整状态，不重拟合/补标签；产出 `candidate_status`、完整 `metrics`、`coverage`、`costs`、`selection_decision`、`audit`。评价代码及真值资源本身也需版本/hash与独立 oracle；未完成前不得在 catalog 宣称该 API 可执行。
5. **反馈回研究问题。** `implementation_failure` 返回工具/数据合同；`supervision_mismatch` 返回比较设计；`insufficient_truth/coverage` 返回资源与可回答范围；`baseline_retained/tie/disagreement/null_result` 保留为研究结果。R 复核后才能形成带理由的 revision；保留原全部候选，不以更多搜索直到显著作为闭环。

DE null 的规范接口、跨重复 FDR 与失败语义已按 4.2 修复。Q09 的有限 signal/null 共同表示例子已执行且保留方法特有监督；下一增量是补齐简单基线、分支/断开/退化共同面板和独立数据集，以及 DE 的异质单位/混合备择面板与适用 NB/voom 候选；不从当前简单 null 自动设默认赢家。其后按具体 R 需求扩展 QC/注释/程序候选，而不是一次性跑遍全部工具。独立科学接受状态保持 `NOT_EVALUATED`，直到对应冻结端点取得足够证据。
