# scLucid 论文 Figure-to-Evidence 蓝图与 C3 复用统计

**第 6 周 · M3c / M4-Prep · 独立草案**　依据 `sprint-r04-baseline`（`852d1d0`）及 `200804e` 的冻结文档。本文规划图表和取数，不报告新实验，不改变 `research-v0.2`、`rq-v2-draft` 或任何验收状态。全部 18 个 Q 家族的 `scientific_validation` 仍为 `NOT_EVALUATED`。

**论文要回答的问题**　对于同一批患者的治疗前后样本，显式记录患者单位、捕获分母和检验背景后，哪些结论会因覆盖门槛、DE 模型或 T 细胞亚群构成而改变？研究者能否据此收窄解读，并让下一位分析者复核这次决定？

[设计冻结总纲](../DESIGN_FREEZE.md)与 [M0 锁定方案](M0_R04_SPRINT_LOCK.md)限定本轮范围。[Claim–Evidence Map](../CLAIM_EVIDENCE_MAP.md)定义证据责任，[核心研究链](CORE_RESEARCH_CHAINS.md)与[方法竞争契约](METHOD_COMPETITION_AND_BENCHMARK.md)分别约束历史重放和公平比较。以下将 M1 的配对模拟部分简称 M1b。

## 1. 双轨论文叙事与 Week 3 决策

### 1.1 先定声明，再定图序

| 候选声明 | 本轮可检验的最小命题 | 证据责任与撤回条件 |
| --- | --- | --- |
| C1 · 统计设计和估计 | 患者是独立单位。合格配对模型在预设场景控制经验 FDR，同模型结果可与合格患者级流程核对。 | 作为支撑估计承担 T2 的设计、校准、数值与真实数据核查。若主张优于标准流程，升至 T1，需同后端消融、独立评价、区间和失败分析。未经比较只报校准范围。 |
| C2 · 敏感性与证据交接，主声明 | 相比单一合格流程，三轴修订能定位哪些解读依赖特定假设，并保留有依据的结论。 | 比较性主张承担 T1。开发集决定规则，独立集按冻结规则检验。若只增加图表、不能改变可解释的判断、几乎全被搁置，或缺少独立支持，就撤回相应增量声明。 |
| C3 · Practical Reuse & Overhead | 在同一契约和输出质量下，报告配置、复用、环境校验和审阅的实际开销。 | T3 支持配置等价、数据保全与重放。科学输出仍承担其 T2/T1 责任。缺少对照分析者的主动用时和质量评价时，只描述工程开销，不能声称节省人力。 |

T1/T2/T3 按具体用途分配，与冻结总纲中划分开发范围的 Tier-1/Tier-2 分开。历史 Q1 的联合 BH 家族只在兼容重放中保留。R04 的 Q03 与 Q06 各自定义检验族，Q07 继承同一个 Q04 节点的表、设计与实际可检验基因背景。

### 1.2 Week 3 Go / Narrow / Block

| 判定顺序 | 可审计条件 | 论文与独立队列动作 |
| --- | --- | --- |
| 先查 C1，失败或不完整 → **Block** | 全零与混合备择逐场景、逐合格后端检查经验 FDR、Monte Carlo 不确定性及预定容差，核查伪重复负对照是否按预期暴露错误。证据 `[PENDING: M1b]`。 | 停止进入 M3b，查明并修复，保留失败记录。不能靠删除失败后端、换 seed 或改投软件期刊绕过统计门禁。 |
| C1 通过，C2 有明确增量 → **Go** | GSE236581 三轴消融对照单流程，有可追溯的判断变化与保留范围，满足事先记录的判据。证据 `[PENDING: M3a]`。 | 进入 Track A。先记录决策、边界与反例，再冻结独立方案。Go 仅授权检验候选主张。 |
| C1 通过，C2 增量不足 → **Narrow** | 单流程已支持相同解读，或额外分支无法给出可操作区分。证据 `[PENDING: M3a]`。 | 在接触独立计数前转 Track B，封存比较结果和收窄理由。M3b 仅检验冻结流程的执行、审阅和限制。 |

若开发分析未完成或判据未登记，决策保持待定。M0 未给出数值优效界值，本草案不代填。判据、比较单位、容差和例外需先在对应评估方案中明确，Week 3 人工决定绑定表 S6，方法竞争始终保持 `selection_status=not_performed`。

两轨均须先完成决策并提交协议标签 `m3b-r04-freeze-v1`，之后才可接触 GSE123813 表达计数。此前仅用 M0 元数据。一次性执行包含预声明分支与敏感性，不作探索性补跑。若独立证据不支持 C2，则继续收窄并保留原结果。若据此改动阈值、模型或资源，该队列转作开发用途，新的独立声明需另找未接触的评价资源。

### 1.3 Track A · Go — 方法与证据治理框架

目标 *Genome Biology* / *Nature Communications*。叙事以 C1 支撑 C2，用 C3 交代实际代价。图题采用问题句，结果到位后再改为数据允许的陈述。

1. **Fig 1　哪些设计错误会改变研究问题？** 从把细胞当重复、分母漂移和群内混合切入，展示患者配对、零计数、固定分数及审阅边界如何进入可执行契约。
2. **Fig 2　模型能否在已知真值下控制误报？** 先核对合格配对流程，再展示错误统计单位的后果。同时给出功效和可估计性，防止把极端保守误读为优势。
3. **Fig 3　多做一次敏感性分析会改变哪一句结论？** 从单流程的原始判断出发，逐轴呈现效应、可比患者、方向和审阅决定的变化。展示受限与保留的结论，允许没有增量。
4. **Fig 4　同一审阅规则能否在盲态 BCC 队列执行？** 按冻结分母从配对组成、固定状态走到多后端 DE 与双向 ORA，展示证据如何限制最终回答。检验规则能否迁移，不要求不同癌种复现同一基因名单。
5. **Fig 5　复核与修订需要多少工作？** 用三队列的配置、节点和时间记录说明哪些步骤可复用，哪些仍需人工判断，哪些根本没有测量。

### 1.4 Track B · Narrow — 可复现证据组织软件

目标 *Bioinformatics* / *GigaScience*。中心问题改为“如何从经审计的研究输入重建结论、找到原始证据并追踪每次显式修订”。沿用第 2 节绑定，不为改投重新筛选结果。

| 收窄后主图 | 保留内容 | 删除或降级的声明 |
| --- | --- | --- |
| B1 ← Fig 1 | `InputRegistry`、任务端口、患者与分母约束、返回 R 的未答问题 | 删除全目录科学验证、全链 QC 和新统计算法的主张。 |
| B2 ← Fig 3 | GSE236581 单个审阅实例，展示源表、父子修订、候选失败与不确定结果 | 删除 C2 优于单流程、识别真实稳健信号和后端排名。完整消融及无增量理由留在 S3、S6。 |
| B3 ← Fig 5 | 三队列按工作流分列配置等价性、复用与开销 | 删除普遍提速、降低人工成本和更高科研准确性的主张。 |

Fig 2 移为补充校准检查，Fig 4 移为独立执行案例。保留完整分母、阴性和失败结果。摘要、标题及图注同步撤下 C2 方法优势、跨癌种机制复现、疗效预测和因果语言。

## 2. Figure-to-Evidence 映射

### 2.1 每张图只读一个绑定文件

以下文件均相对仓库的 `validation_outputs/work/`。**已核**表示已核对现有文件结构，只支持标明的历史或设计用途。**拟议**表示后续交付的取数约定，文件名与字段仍须和产出方核对，本草案没有生成这些 JSON，也不假定现有 API 已输出它们。正式出图时锁定单个文件的相对路径、SHA-256 与版本，缺失或不符即保留占位，不从相近文件、摘要或旧图补值。

表内 `x.{a,b}` 表示 `x.a` 和 `x.b` 两个同级字段，`[*]` 遍历所有记录，`<id>` 代入实际键。`S` 表示 `$.summary[*]`，`E` 表示 `$.effects[*]`，`D` 表示 `$.decisions[*]`，`C` 表示 `$.cohorts.<cohort>[*]`。同一行前缀只在所列文件内展开。图、正文、补表共用同一取数定义。

| 图与证据责任 | 数据与拟画面板 | 唯一绑定文件 | 数值或结构字段 | 图注红线 |
| --- | --- | --- | --- | --- |
| **Fig 1 · C1 / C2** | GSE236581 历史 R04。a 患者配对和输入，b Q03 与 Q06 分支，c 返回 R 审阅 | 已核 `core_research_chains_20261203/final/gse236581/store/runs/20261203T072320Z-8af99f8f81e8/run.json` | `$.specification.research.{entry,question}`、`$.inputs.cells.reference.sha256`、`$.specification.tasks[*].{id,question_ids,inputs,parameters}`、`$.eligibility.order`、`$.feedback.{research_status,alternatives,unanswered}` | 此 run 只覆盖组成和固定状态。Q04→Q07 在 Fig 3 展开。捕获比例不可写成组织绝对丰度，表达代理不可写成杀伤功能。 |
| **Fig 2 · C1** | 配对合成全零、混合备择。a 模型 × 场景 FDR 区间，b 功效/偏差/覆盖，c 失败与负对照 | 拟议 `m1b_r04/paired_de_benchmark.json` | `[PENDING: M1b]`　`S.{scenario_id,backend,role,alpha,empirical_fdr,mc_ci_low,mc_ci_high}`、`S.{power,effect_bias,ci_coverage,estimable_fraction,n_planned,n_evaluable,n_failed,n_non_estimable,status}` | 校准仅限模拟设定。细胞级 DE 仅为误用示范。旧 Welch 全零试验不替代配对多后端基准。 |
| **Fig 3 · C2，C1 支撑** | GSE236581 开发。a 单流程及覆盖，b 同患者多后端，c T 亚群分层，d 判断变化与保留 | 拟议 `m3a_r04/gse236581_ablation.json` | `[PENDING: M3a]`　`E.{axis,branch_id,endpoint_id,backend,stratum,min_cells,n_pairs,estimate,ci_low,ci_high,q_value,status}`、`D.{endpoint_id,axis,baseline,reviewed,category,reason}`、`$.flow[*].{axis,family,n_planned,n_comparable,n_changed,n_retained,n_deferred}` | 开发队列已经查看过。覆盖不变可原样报告，显著性跨线不单独定义脆弱。亚群差异不可推断细胞内在重编程。 |
| **Fig 4 · C2 独立检验** | 盲态 GSE123813 BCC。a 实际可用配对，b T 内组成与状态，c 全 T 及预设分层 DE→ORA，d 审阅去向 | 拟议 `m3b_r04/gse123813_one_shot.json` | `[PENDING: M3b]`　`$.freeze.{tag,protocol_sha256,decision_sha256}`、`$.eligibility.{n_planned_pairs,n_matched_pairs,n_excluded_pairs}`、`E.{question_id,endpoint_id,denominator,stratum,backend,n_pairs,estimate,ci_low,ci_high,q_value,status}`、`$.ora[*].{direction,term,background_size,query_size,q_value,status}`、`D.{family,endpoint_id,axis,baseline,reviewed,category,reason}`、`$.flow[*].{axis,family,n_planned,n_comparable,n_changed,n_retained,n_deferred}`、`$.review.unanswered` | M0 的完整配对数不能代填可分析数。仅限 T 细胞分母及配对治疗期关联。`no_association_detected` 不可写作无生物效应，配对重塑不可写作 `R×T` 或治疗因果。 |
| **Fig 5 · C3** | Lee CRC、GSE236581、GSE123813。a 配置行数，b 缓存命中与耗时，c R 校验，d 审阅与每次重算 | 拟议 `m3c_r04/reuse_overhead.json` | `[PENDING: M3c]`　`C.{json_loc,builder_loc,spec_equal}`、`C.repeat.{cache_hits,nodes_total,wall_s,r_fingerprint_s}`、`C.primary.{wall_s,r_fingerprint_s}`、`C.{saved_s,review_checkpoints}`、`C.revisions[*].{revision_id,retained_nodes,recomputed_nodes,recomputed_fraction}`、`C.revisions[*].child.nodes_total` | 不汇总成跨队列速度排名。缺少匹配重放时留空，不能把机器耗时折算成人工时间。 |

### 2.2 Extended Data 与补充表

| 编号与目标 | 数据来源及唯一绑定文件 | 精确取数字段与用途 | 限制 |
| --- | --- | --- | --- |
| **ED1 · C3 / C1** | Lee CRC，已核 `core_research_chains_20261203/final/lee/primary/tables/effects/state.json` | `$.data[*].{group,score,condition1,condition2,n_pairs,difference,ci_low,ci_high,q_value,multiplicity_family,status,reason}`。`group="T cells"` 对应 10 对，保留其余行。 | R02 肿瘤减邻近正常，保留 `population_features → population_comparison` 联合校正。不能充当治疗队列复现。 |
| **ED2 · C1 / C2** | GSE236581，已核 `q04_q07_gse236581_20261203/final/verification.json` | `$.primary.pairs` 为历史 15 对。`$.primary.directions.<dir>.{background_genes,selected_genes,eligible_terms,significant_terms}` 及 `$.coverage50.directions.<dir>` 的同名字段，`<dir>` 取 `up`、`down`。 | 仅为既有单后端分母核查，不能填入 Fig 3 的多后端结果。ORA 没有达到阈值的条目不能排除功能变化。 |
| **ED3 · C2** | GSE123813，已核 `m0_independent_cohort_audit_20261208/independent_cohort_manifest.json` | `$.blinding_status`，令 `M=$.selected_cohort.cohort_summary`。`M.n_complete_pairs` 为 11 对，`M.n_specimens` 为 22 份样本，`M.tcell_meta_clusters` 键数为 9。门控依据取 `$.selected_cohort.design_and_denominator_constraints.{whole_tme_composition_note,prespecified_q03_universe,prespecified_q04_universe}`。 | 仅 `METADATA_ONLY_UNTOUCHED`，不显示表达或推断结果。禁用 `all_metadata` 推断全 TME 组成。 |
| **ED4 · C3** | Lee CRC 与 GSE236581，已核 `core_research_chains_20261203/final/verification.json` | `$.cases.<case>.runs.<phase>.{run_id,reused}`，`<case>` 取 `lee`、`gse236581`，`<phase>` 取 `primary`、`repeat`、`coverage50`。展示逐任务复用布尔矩阵。 | 展示历史耦合与解耦的依赖差异。不同图结构、不同任务量，不用旧布尔值推算时间。 |
| **S1 · C1** | GSE236581，已核 `q04_q07_gse236581_20261203/input/verification.json` | `$.sources.{counts,cell_metadata,study_design,hallmark_gmt}` 下的 `sha256`，`$.outputs["counts.json"].sha256`、`$.outputs["metadata.json"].sha256`、`$.{n_cells,n_samples,n_genes,independent_checks}`。 | 核对计数聚合、源文件与资源身份，不能据此宣称已验证上游 QC/注释。 |
| **S2 · C1** | 合成，拟议 `m1b_r04/paired_de_benchmark.json` | `[PENDING: M1b]`　`$.replicates[*].{scenario_id,backend,replicate_id,seed,n_tested,n_true_null,n_true_alt,n_rejected,n_false,n_true_positive,fdp,status,reason}`，`S.{mean_raw_p_type1_error,mean_bh_rejection_fraction,mc_method}`。 | 按独立模拟重复给分母、真值和失败，禁止只保留成功重复。 |
| **S3 · C2** | 开发，拟议 `m3a_r04/gse236581_ablation.json` | `[PENDING: M3a]`　Fig 3 全量 `E`、`D`，另取 `E.{family,contrast,scale,roster_sha256,universe_sha256,p_value,reason}`、`$.candidates[*].{id,run_id,status,reason}`、`$.coverage[*].{level,group,total_pairs,pairs_ge20,pairs_ge50,zero_samples}` 与 `$.selection_status`。 | 按轴、检验族和预设对象逐项展示，保留失败、不可比和未测。不得只给各法交集。 |
| **S4 · C2** | 独立，拟议 `m3b_r04/gse123813_one_shot.json` | `[PENDING: M3b]`　Fig 4 全量 `E`、`D` 与 `$.ora[*].{branch_id,parent_q04_key,direction,term,collection_sha256,background_sha256,background_size,query_size,p_value,q_value,status,reason}`，`$.exclusions[*].{unit_id,branch_id,reason}`。 | 正负方向分别校正。无选中基因时报告不可估计，不降低阈值，也不作独立功能验证。 |
| **S5 · C3** | 三队列，拟议 `m3c_r04/reuse_overhead.json` | `[PENDING: M3c]`　按第 3 节展开 `C` 与 `C.revisions[*]`，带出 `C.missing`，源观察记录绑定 `$.observations_sha256`。 | 主运行、重放与修订分列，不能用修订代替同规格重放。 |
| **S6 · C1 / C2** | 合成与开发的 Week 3 决策，拟议 `m3a_r04/selection_decision.json` | `$.c1.{source_sha256,rule,status}` `[PENDING: M1b]`，`$.c2.{source_sha256,baseline_id,rule,status}` 与 `$.{track,rationale,decided_at,reviewer,selection_status}` `[PENDING: M3a]`。 | 只选择论文范围。记录需早于独立计数访问，不将人工决定写成方法优胜。 |

### 2.3 图中数字如何回到源证据

**Fig 2 的统计单位。** `[PENDING: M1b]`　同一场景、同一模拟重复向各后端提供相同的计数、患者配对、对比、过滤规则和检验族。合格对照包括 `linear_model_logcpm`、配对 PyDESeq2（`deseq2`）、R edgeR-QLF（`edger_qlf`）和 R limma-voom（`limma_voom`）。另列同模型的专家患者级实现与误用细胞级检验的负对照，避免把防止伪重复的收益归给某个估计器。

- 对每次重复用 S2 的 `n_false / max(n_rejected, 1)` 计算 FDP，跨全部计划重复等权平均为经验 FDR。全零时等于发生任一错误拒绝的重复占比，可用 Clopper–Pearson 区间。混合备择按重复的 FDP 分布估计 Monte Carlo 区间，记录预定算法，不能沿用二项区间。
- 原始 P 值误报率、BH 拒绝比例、经验 FDR 分列。功效分母为相应真备择数，零分母留空。区间覆盖、偏差只在真值与模型尺度对应时报告。计划重复有失败或无有限检验时，主汇总标 `incomplete` 并保留空值。旧 `pseudobulk_de_null_audit.json` 的 `$.metrics.empirical_fdr` 是定义文本，不能当成实测值。

**Fig 3–4 的增量。** `[PENDING: M3a]` / `[PENDING: M3b]`　开发参照为同一患者、同一输入的合格单流程，沿用历史配对 `linear_model_logcpm` 作为可复核起点，在 S6 明记最终参照。先保存该流程允许的原句，再记录各修订允许的句子及理由。建议两份拟议取数文件共用下列规则。

| 轴 | 固定条件与应展示的变化 | 判读规则 |
| --- | --- | --- |
| 覆盖 `20→50` | 阈值取 `E.min_cells`。双访视均达标才进入对应表达比较，逐支核对 `E.n_pairs` 与 `E.roster_sha256`。Q03 保留完整样本 × 群体名册与观测零。 | 缺测状态不补零。名册变化先解释样本选择，名册不变如实标明。 |
| Q04 后端 | 每个候选独立封存，固定患者聚合、对比、协变量与基因过滤。记录 `E.{backend,contrast,scale,universe_sha256}`、方向、区间和失败原因。 | 同估计对象才比较方向。同尺度才比较幅度。实际检验背景不同时展示差集及分母，不拼接最佳 P 值。 |
| T 亚群 | `E.stratum` 区分全 T、预设粗类和细亚群。并列 T 内 Q03 组成、固定 Q06 代理分数和各可估计层的 Q04→Q07。 | 分层改变估计对象。全 T 与层内不一致只提示混合解释。不能用有结果的亚群替换全 T 主分析。 |

开发队列的覆盖核查待准备产物生成后，可对照 `m3a_gse236581_t_substates_prep_20261210/substate_coverage.csv` 的同名列，核对 `level,group` 后写入 S3 的 `$.coverage[*]`。独立队列只按冻结标签下的协议取数。当前协议草案 `validation/analysis/gse123813_m3b_protocol.json` 的 `$.Q03.denominator`、`$.Q04.coarse_groups`、`$.Q06.score_key`、`$.Q07.background` 和 `$.sensitivity_revisions[*].id` 可用于核对设计，不能把协议的预期人数抄作观察结果。

拟议 `D` 以 `(family, endpoint_id, axis)` 唯一标识一次审阅，`E` 另加 `branch_id` 定位原结果。`D.category` 区分预定扰动范围内保留、模型依赖、覆盖受限、混合解释待解和不可判定。`D.baseline` 与 `D.reviewed` 存允许的声明级别，`D.reason` 记录依据。每个 `$.flow[*]` 按族和轴计数。`n_planned` 包括预设的全部端点，`n_comparable` 为可判断是否改变的端点，`n_changed` 和 `n_retained` 将其分尽，剩余为 `n_deferred`。同时展示原始状态，避免把两次未检出计作保留的正向信号。没有外部真值时不报诊断准确率。Fig 4 沿用 S6 冻结的规则，与 Fig 3 分开统计。即使独立流程运行成功，若只能证明证据可追溯，结论也须收窄到这一层。

**源绑定。** 每条拟议效应、ORA 或判断记录通过 `source_refs[*]` 指到 `run_id`、`task_id`、`output`、`where`、`row_positions` 和 `source_sha256`。多来源只用于核验单个绑定文件的构建过程。按以下路径回查，CSV 只供人工查阅，空值和精确值以 JSON 为准。

| 要核对的环节 | 现有源记录与字段 |
| --- | --- |
| 身份与选择 | `store/competitions/<competition_id>/competition.json` 的 `$.candidates.<id>.{status,reason,run}`、`$.frozen.specification_sha256`、`$.selection_status`。失败前尚无 run 时保留候选和原因，不虚构源行。 |
| 数值与背景 | `store/runs/<run_id>/run.json` 的 `$.tasks.<task_id>.outputs.<output>.{path,sha256}` 指向对象表。Q03/Q06 读 `$.data[*].{group,difference,ci_low,ci_high,n_pairs,p_value,q_value,status,reason}`，Q04 读 `$.data[*].{gene,logfoldchanges,pvals,pvals_adj}`，区间仅在后端提供时读 `ci_lower,ci_upper`。Q07 的 `$.nodes.<ora>.parents.table` 与 `.parents.design` 必须同时等于该分支 `$.nodes.<de>.key`，再核对 ORA 表 `$.data[*].{term,query_size,background_size,background_sha256,q_value,status,reason}`。 |
| 从结论回到行 | `review.json` 的 `$.source_run.{run_id,sha256}`、`$.findings[*].{assessment,limitations,next_step}`、`$.findings[*].evidence[*]` 和 `$.figures[*].evidence`，逐一匹配端口、筛选条件、零起点行号和哈希。`$.research.unanswered` 保留未答问题。`$.interpretation_status=CALLER_SUPPLIED_DRAFT` 表示 `export_research_review` 只导出草稿，不能算人工签署。 |

图注将 `no_association_detected` 写作“在当前样本与预设阈值下未检出关联”，`not_estimable` 写作“现有信息不足以估计”，`not_assessed` 写作“未评估”，`conflicting_evidence` 列出矛盾分支。计算 `FAILED`、后继 `BLOCKED` 和空选择各留原因。无检出、不可估计、未执行均不填成效应零。

## 3. Claim C3 · Practical Reuse & Overhead

### 3.1 统计单位与横向填表

唯一汇总源为拟议的 `validation_outputs/work/m3c_r04/reuse_overhead.json`。一行 `C` 对应一个队列、一份主规格、一个候选后端及一次匹配重放机会，以全表唯一的 `case_id` 标识。不同 DAG、后端、机器或测量批次分行。共用的人工事件按 ID 去重。Lee 沿用历史联合设计，不能为匹配 R04 模板改写检验族。

| 队列键 | 研究入口和可测范围 | 原 JSON / Builder 行数 | 重放命中 / 总节点 | 节省秒数 / R 校验秒数 | 人工检查点 / 各次重算比例 |
| --- | --- | --- | --- | --- | --- |
| `Lee_CRC` | GSE132465，R02 联合链，通用 Builder 仅在等价时比较 | `[PENDING: M3c]` | `[PENDING: M3c]` | `[PENDING: M3c]` | `[PENDING: M3c]` |
| `GSE236581` | R04 开发，区分历史拆分链和完整多后端链 | `[PENDING: M3c]` | `[PENDING: M3c]` | `[PENDING: M3c]` | `[PENDING: M3c]` |
| `GSE123813` | R04 独立，仅使用 M3b 预定执行留下的记录 | `[PENDING: M3c]` | `[PENDING: M3c]` | `[PENDING: M3c]` | `[PENDING: M3c]` |

稿件占位与机器值分开。`[PENDING: M3c]` 沿用同一占位规则专指尚未完成的复用统计。实填 JSON 只接受规定类型，无法观测的字段写 `null` 并在 `C.missing` 用相对本行的 JSON Pointer 逐项解释，例如 `/repeat/wall_s` 对应 `not_run`。已知无修订用空数组，未记录是否发生修订用 `null`。零只表示实测为零。

### 3.2 可提取的 JSON Schema

下方为完整的 JSON Schema Draft 2020-12。它约束统计文件，不改动研究规格。`primary` 是主运行，只有确认冷缓存时才能用于计算节省时间。`repeat` 与每个 `child` 复用同一种运行结构。

```json
{
  "$schema": "https://json-schema.org/draft/2020-12/schema",
  "title": "scLucid C3 reuse and overhead",
  "type": "object",
  "additionalProperties": false,
  "required": ["schema_version", "observations_sha256", "cohorts"],
  "properties": {
    "schema_version": {"const": "sclucid-c3-v0.1"},
    "observations_sha256": {"$ref": "#/$defs/sha"},
    "cohorts": {
      "type": "object", "additionalProperties": false,
      "required": ["Lee_CRC", "GSE236581", "GSE123813"],
      "properties": {
        "Lee_CRC": {"$ref": "#/$defs/cases"},
        "GSE236581": {"$ref": "#/$defs/cases"},
        "GSE123813": {"$ref": "#/$defs/cases"}
      }
    }
  },
  "$defs": {
    "sha": {"type": "string", "pattern": "^[a-f0-9]{64}$"},
    "id": {"type": "string", "minLength": 1},
    "count": {"type": ["integer", "null"], "minimum": 0},
    "seconds": {"type": ["number", "null"], "minimum": 0},
    "cases": {"type": "array", "minItems": 1, "items": {"$ref": "#/$defs/case"}},
    "case": {
      "type": "object", "additionalProperties": false,
      "required": ["case_id", "entry", "backend", "json_loc", "builder_loc", "spec_equal",
                   "primary", "repeat", "saved_s", "review_checkpoints", "revisions", "missing"],
      "properties": {
        "case_id": {"$ref": "#/$defs/id"},
        "entry": {"enum": ["R02", "R04"]},
        "backend": {"$ref": "#/$defs/id"},
        "json_loc": {"$ref": "#/$defs/count"},
        "builder_loc": {"$ref": "#/$defs/count"},
        "spec_equal": {"type": ["boolean", "null"]},
        "primary": {"$ref": "#/$defs/run"},
        "repeat": {"$ref": "#/$defs/run"},
        "saved_s": {"type": ["number", "null"]},
        "review_checkpoints": {"$ref": "#/$defs/count"},
        "revisions": {"type": ["array", "null"], "items": {"$ref": "#/$defs/revision"}},
        "missing": {
          "type": "object", "propertyNames": {"pattern": "^/"},
          "additionalProperties": {
            "enum": ["not_run", "not_measured", "not_applicable", "not_comparable", "failed"]
          }
        }
      },
      "if": {"properties": {"saved_s": {"type": "number"}}},
      "then": {"properties": {
        "primary": {"properties": {"status": {"const": "COMPLETED"}, "cache_hits": {"const": 0}, "wall_s": {"type": "number"}}},
        "repeat": {"properties": {"status": {"const": "COMPLETED"}, "wall_s": {"type": "number"}}}
      }}
    },
    "run": {
      "type": "object", "additionalProperties": false,
      "required": ["run_id", "status", "nodes_total", "cache_hits", "wall_s", "r_fingerprint_s"],
      "properties": {
        "run_id": {"type": ["string", "null"], "minLength": 1},
        "status": {"enum": ["COMPLETED", "FAILED", "NOT_RUN"]},
        "nodes_total": {"$ref": "#/$defs/count"},
        "cache_hits": {"$ref": "#/$defs/count"},
        "wall_s": {"$ref": "#/$defs/seconds"},
        "r_fingerprint_s": {"$ref": "#/$defs/seconds"}
      },
      "if": {"properties": {"status": {"const": "COMPLETED"}}},
      "then": {"properties": {
        "run_id": {"$ref": "#/$defs/id"},
        "nodes_total": {"type": "integer", "minimum": 1},
        "cache_hits": {"type": "integer"}
      }},
      "else": {"properties": {"nodes_total": {"type": "null"}, "cache_hits": {"type": "null"}}},
      "allOf": [{
        "if": {"properties": {"status": {"const": "NOT_RUN"}}},
        "then": {"properties": {"run_id": {"type": "null"}, "wall_s": {"type": "null"}, "r_fingerprint_s": {"type": "null"}}}
      }]
    },
    "revision": {
      "type": "object", "additionalProperties": false,
      "required": ["revision_id", "parent_run_id", "parent_sha256", "child",
                   "retained_nodes", "recomputed_nodes", "recomputed_fraction"],
      "properties": {
        "revision_id": {"$ref": "#/$defs/id"},
        "parent_run_id": {"$ref": "#/$defs/id"},
        "parent_sha256": {"$ref": "#/$defs/sha"},
        "child": {"$ref": "#/$defs/run"},
        "retained_nodes": {"$ref": "#/$defs/count"},
        "recomputed_nodes": {"$ref": "#/$defs/count"},
        "recomputed_fraction": {"type": ["number", "null"], "minimum": 0, "maximum": 1}
      },
      "if": {"properties": {"recomputed_fraction": {"type": "number"}}},
      "then": {"properties": {
        "child": {"properties": {"status": {"const": "COMPLETED"}}},
        "retained_nodes": {"type": "integer", "minimum": 1},
        "recomputed_nodes": {"type": "integer"}
      }}
    }
  }
}
```

### 3.3 采集口径与跨字段校验

`[PENDING: M3c]`　拟将原始观察记录单独绑定到 `validation_outputs/work/m3c_r04/reuse_observations.json`，其字节 SHA-256 对应汇总源的 `$.observations_sha256`。该文件只用于复核，Fig 5 和 S5 不从中二次取值。设 `O=$.cases.<case_id>`。主运行和重放比较的是 `ArtifactStore` 的冷暖状态，不推断操作系统文件缓存已清空。同一观察批次记录 `O.{cohort,entry,backend,hardware,threads,source_digest,inputs_sha256,environment_sha256,store_policy}`。无 Q04 分支时 `backend` 记 `none`。下列等式与身份约束需在制表时逐行复核，不能仅靠结构校验推断通过。

| 统计量与 JSON 目标 | 原始来源与计算口径 | 可比性与失败处理 |
| --- | --- | --- |
| 配置 `C.{json_loc,builder_loc,spec_equal}` | `O.config.{json_source,builder_source}` 保存冻结片段、路径与内容哈希。统计原始 JSON 非空物理行、Python 非空且非纯注释物理行。包含导入、显式参数、审阅声明和项目专用辅助代码，排除两侧共用的数据准备与执行。将行数存入 `O.config.{json_loc,builder_loc}`，由 `O.config.{json_spec_sha256,builder_spec_sha256}` 核对等价。 | 两侧用同一 `research-v0.2` 校验，严格解析、键排序、保留数组顺序和类型、禁止非有限数，再对规范 JSON 求哈希。禁止压缩为单行或藏入外部配置。不等价则公开差异，不计算缩减收益。没有适用 Builder 时留空。 |
| `ArtifactStore` 命中 `C.primary`、`C.repeat` 和 `C.revisions[*].child` 下的 `cache_hits / nodes_total` | `O.runs.<run_id>.{path,sha256}` 绑定 `store/runs/<run_id>/run.json`。`nodes_total` 为 `$.specification.tasks[*].id` 的任务数，须与 `$.nodes` 键集一致。`cache_hits` 为 `$.nodes.<task_id>.reused=true` 的数量。 | 每任务计一次，不计输入登记、端口、图片或对象文件。检查 `$.execution_status`、`$.tasks.<task_id>.status` 和对象键，命中数不得超过总数。失败保留原始任务状态，禁止以成功子集计算命中率。 |
| 运行与节省 `C.primary.wall_s`、`C.repeat.wall_s`、`C.saved_s` | `O.runs.<run_id>.{start_ns,end_ns}` 用同一单调时钟包围 `run_research` 调用至返回已封存 run，差值除以 `10^9` 得秒。`saved_s = primary.wall_s − repeat.wall_s`，允许负数。 | 主运行用空对象缓存，重放用同一 store。规格、输入、代码、硬件、线程、环境与输出哈希须匹配。部分命中单列，注明是否全命中。不含下载、安装、人工审阅和制图。无匹配计时不估算。 |
| 外部 R 指纹 `r_fingerprint_s`，每个 run 单列 | `O.runs.<run_id>.r_probes[*].{task_id,backend,phase,start_ns,end_ns,status}`。取运行内 R 身份探测与比对的各段时间并集，换算秒。用 `$.external_environments.<task_id>`、`$.tasks.<task_id>.environment_verification` 回查身份及状态。 | 包含缓存命中时的校验，排除 DE 拟合与运行外的竞争预检。该时间已含在 `wall_s` 中，不重复加总。无 R 用 `not_applicable`，有 R 无独立计时用 `not_measured`。不能从候选 `costs.elapsed_seconds` 或文件时间倒推。 |
| 人工检查点 `C.review_checkpoints` | `O.checkpoints[*].{event_id,reviewer,decided_at,run_id,stage,decision,evidence_sha256}`，按已签署且有依据的 `event_id` 去重。记录设计/分母确认、候选冲突审阅、修订决定或最终声明审阅。 | 同次决定涉及多个任务只计一次。自动反馈、重复导出和草稿数量不计。没有人工日志记未知。不能用检查点数量推算分析者主动用时。 |
| 显式修订 `C.revisions[*]` | `O.revisions[*].{revision_id,parent_run_id,parent_sha256,child_run_id,rationale,decisions}`。按子 run 的 `$.revision.{parent_run_id,parent_sha256,rationale,decisions}` 和 `$.parent_run.{run_id,sha256}` 验证直接父级。`retained_nodes` 是父子共有的同一任务 ID 数，`recomputed_nodes` 统计其中在子 run 未命中的节点，`recomputed_fraction = recomputed_nodes / retained_nodes`。固定 DAG 下分母即 `child.nodes_total`，分子等于该数减 `child.cache_hits`。 | 每次 `revise_research` 单列。它只返回新规格，未执行的子任务记 `NOT_RUN`，失败或无分母时比例为空。任务拓扑改变时另列新增和删除 ID，禁止把新增任务算作重算。 |

主运行或重放只有完整的 `COMPLETED` 记录才形成可比时间对。`NOT_RUN` 是本统计层的缺失标识，此时运行 ID、节点数和时间均为空。未计时的历史运行可以核对布尔命中，不能追补计时。每个修订另核对父 run 哈希未变，重复重放、自动重试或候选间共享缓存不算显式修订。拓扑有变时，用 `O.revisions[*].{added_ids,removed_ids,retained_ids}` 核对分母，并在 S5 单列。

**独立队列例外**　M3b 只允许冻结方案内的一次性执行。若未安排同规格重放，`C.repeat.status` 写 `NOT_RUN`，`C.saved_s` 与重放命中、耗时均保留 `null`。仍可报告实际采集的主运行和预置修订开销。不得为填满三队列表重新分析 BCC。

## 4. 审稿人高频问题预演 · Top 6 Anticipated Reviewer Critiques & Pre-built Evidence Responses

以下为答辩口径。只在对应来源通过核对后引用结果。证据缺失时保留限定语，不能把拟议检查写成已经通过。

| 审稿质疑 | 可直接用于回复的核心论点 | 应随回复提交的证据与撤回边界 |
| --- | --- | --- |
| **1　为何只验证 R04，不覆盖全部 18Q？** | 目录描述可提出的研究问题。R04 同时涉及配对单位、组成分母、固定状态、多模型 DE 和依赖性富集，适合逐项检查错误如何传到结论。每类新任务仍需要相应真值和评价设计。 | Fig 1–4、S2–S4 列实际覆盖的 Q03/Q06/Q04/Q07 分支。Lee 仅作复用参照。不得把一次执行扩展成全目录科学验证。 |
| **2　为何没有 raw counts → QC/PP 全链？** | 本研究从经审计的公开计数矩阵、作者标签和元数据开始，固定上游以隔离下游设计选择。核对细胞与标本身份、计数聚合、输入哈希和任务输出。作者标签、捕获及上游处理仍可能引入偏差。 | S1 与 Fig 1 的输入登记、ED3 的分母依据、S4 的排除记录。仅称“冻结输入到审阅和修订的重放”，不声称从原始测序到结论全程验证或纠正上游偏差。 |
| **3　配对 pre/post 能说明 Responder 交互吗？** | 对可加尺度，定义 `Δᵢ = postᵢ − preᵢ`。当前目标是患者内平均变化，计数模型报告相应链接尺度上的时间系数。`Response × Time` 关注应答者与非应答者的变化差，需有效应答标签、各组配对支持和可识别的交互模型。交互本身也不确立因果。 | Fig 1、Fig 3–4 的对比、配对数和区间。保留取样、时间与治疗混杂。交互、机制与预测列入 `unanswered`，不以一组显著而另一组未显著代替交互检验。 |
| **4　BCC 只有 11 对且分母限于 T 细胞，结论是否受限？** | 是。ED3 的 11 对来自盲态元数据。分选门组合随样本变化，部分患者只有 T 细胞捕获。Q03 限于 `tcell_metadata` 内 9 个亚群，用标本内全部捕获 T 细胞作分母并保留零。Q04/Q06 以全 T 为主，分层只作预设敏感性。 | ED3 提供限制依据。Fig 4、S4 逐支报告有效配对、区间和不可估计原因 `[PENDING: M3b]`。不能推断全 TME 浸润、罕见亚群无变化或 CRC 机制已跨癌种复制。 |
| **5　与 Scanpy、Seurat、scverse、pertpy 的差异在哪里？** | 可在既有分析生态中使用相同统计工具。这里检验的增量是将问题、输入角色、单位、分母、竞争分支、未答问题和修订理由绑定到可追查的源行。对手是同输入、同后端、同交付要求的合格人工流程。 | Fig 1 展示契约，Fig 3 和 S3 展示增量 `[PENDING: M3a]`，Fig 5 和 S5 展示成本 `[PENDING: M3c]`。没有逐工具同条件基准，不宣称对方缺少这些能力或软件整体优越。 |
| **6　R 依赖会影响 Python 安装吗？** | 现有 `pyproject.toml` 的基础依赖不含 R，PyDESeq2 位于可选依赖。选择 edgeR-QLF 或 limma-voom 时另需可用的 `Rscript` 与相应包。应记录缺失或身份变化，禁止静默换模型。只运行 Python 路径不能宣称完成四后端验证。 | 核对基础安装与可选依赖声明，提供无 R 的 Python 路径、启用 R 的环境指纹、缺依赖失败记录和 S5 单独计时 `[PENDING: M3c]`。未经独立安装测试不承诺所有平台即装即用。 |

**M4 组稿前核对**　将 S6 的论文范围同步到题名、摘要与图注。逐图确认唯一绑定、源表哈希、分母、检验族、失败和未答问题，回读封存的 run、竞争记录、审阅草稿与修订父链。核对独立队列冻结顺序及 C3 缺测原因。`v0.2.0` 的打包与安装证据另行验收。仍待填的内容不进入结果性陈述，不据此改写科学验证状态。
