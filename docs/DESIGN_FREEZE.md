# scLucid 设计冻结总纲（Design Freeze Charter）

**生效日期：** 2026-12-10  
**基线标签：** `sprint-r04-baseline` (`852d1d0`)  
**当前状态：** `rq-v2-draft` (`8R + R-custom / 18Q`，`research-v0.2`) 架构冻结；全目录 18 个 Q 家族仍保持 `scientific_validation=NOT_EVALUATED`。  
**执行细则：** [M0 R04 Sprint Lock](roadmap/M0_R04_SPRINT_LOCK.md) · **功能目录：** [Research Catalog](research_catalog.md) · **执行参考：** [Research API](api/research.md)

本文件是 scLucid 架构定位、R/Q 分层冻结、包内模块化实现规范与 `R04` 冲刺路线的精炼总纲，用于取代分散的历史阶段笔记（已归档至 `docs/archive/`），作为冲刺期间的设计单一依据。

---

## 1. 定位与发表边界（Positioning & Publication Scope）

- **核心定位**：scLucid 是以肿瘤单细胞数据为起点、面向生物学与临床研究问题的**分析设计与证据治理框架（Research Execution & Evidence Layer）**。它不与 Scanpy/Seurat/scverse 竞争底层算法发明，而是聚焦肿瘤单细胞研究中最常见、最影响结论可靠性的四类失误：
  1. 统计单位错配（将细胞当作独立生物重复进行差异分析）；
  2. 群落组成（composition）与细胞内状态（state）混淆及分母漂移；
  3. 发现与评估同源（double-dipping）或未绑定基因全集背景的富集解释；
  4. 方法/覆盖阈值敏感性不透明（仅报告最显著分支）与静态几何/先验互作的因果越界。
- **发表与验证策略**：瞄准方法与证据框架类期刊（如 *Genome Biology* / *Nature Communications* / *Genome Medicine* 方向），**严禁平铺兜售未验证的 18Q 全家桶**。本轮必须通过一条完整打穿的垂直脊柱（`R04`）——结合可控模拟（`C1`）、开发队列多维敏感性消融（`C2`）与盲态独立队列一次性验证（`M3b`）——以实证检验“显式设计审查 + 多方法竞争 + 敏感性修订”能否稳定分离脆弱/模型依赖发现与稳健的患者级信号。

---

## 2. 8R + R-custom / 18Q 与肿瘤单细胞研究趋势对齐

`rq-v2-draft` 将肿瘤单细胞常见科学问题拆解为 8 个研究入口（`R01–R08` + `R-custom`）与 18 个有边界的分析任务家族（`Q01–Q18`），完整覆盖当前领域主流研究范式（见 [Claim–Evidence Map](CLAIM_EVIDENCE_MAP.md)）：

| 研究方向（领域趋势） | 对应 R 入口 | 核心 Q 家族 | 关键科学边界 |
| --- | --- | --- | --- |
| 图谱构建、细胞身份与恶性界定 | `R01` | `Q01`, `Q02` | 身份证据 ≠ 恶性认证；保留 `uncertain`，不因阴性 CNV 单独判定正常 |
| 肿瘤与微环境异质性、复发元程序 | `R02` | `Q03–Q07`, `Q11` | 组成与状态分列；程序发现（`Q05`）与冻结测量（`Q06`）严格解耦 |
| 发生、进展、转移与跨背景比较 | `R03` | `Q03–Q07`, `Q10`, `Q14` | 器官/采样与疾病效应不可分离时不强行归因转移 |
| **治疗响应、耐药重塑与残留（本轮主线）** | **`R04`** | **`Q03`, `Q04`, `Q06`, `Q07`**（可选 `Q05/Q08/Q09/Q10/Q13`） | 配对治疗前后重塑 ≠ `Response × Time` 交互因果；不靠降阈值挽救未检出 |
| 状态可塑性、动态几何与调控假说 | `R05` | `Q05–Q10` | `Q09` 静态拟时序几何不可替代 `Q10` 实测克隆/谱系；`Q08` 固定先验 ≠ 因果驱动 |
| 空间组织生态与配体-受体互作 | `R06` | `Q03`, `Q06`, `Q11–Q13` | `Q11` 样本共变 ≠ `Q12` 切片内空间结构 ≠ `Q13` 表达先验互作 |
| 靶点覆盖、微扰响应与实验优先级 | `R07` | `Q02`, `Q04`, `Q06`, `Q08`, `Q13`, `Q15`, `Q16` | RNA 覆盖度 ≠ 蛋白表达/安全性；`Q16` 保留严格基线对照（目前无公共适配器） |
| 跨队列迁移、临床关联与抗泄漏预测 | `R08` | `Q14`, `Q17`, `Q18` | `Q17` 基线关联 ≠ `Q18` 独立冻结预测评估；开发与独立评估角色强制隔离 |

**扩展原则**：未来引入空间组学新算法、多组学/表观参考或基础/微扰模型时，均作为新适配器挂载到既有 Q 家族下并遵循同一输入/单元/背景契约，**不再破坏或频繁重构 8R/18Q 主干定义**。

---

## 3. 分层冻结政策（Layered Freeze Policy）

自 2026-12-10 起至 `M3b` 独立队列验证闭环之前，仓库执行严格的两层冻结：

1. **Tier-1 核心验证脊柱（Active Spine — 唯一允许推进开发的路径）**：
   - 研究入口：`R04`（配对治疗期重塑 *paired treatment-associated remodeling*）。
   - 标准主链路：
     - 解耦 `Q03`（`composition_features` → `composition_comparison`，固定观测宇宙与 CLR，完整保留零计数）；
     - 解耦 `Q06`（`sample_summary` → `score_comparison`，冻结预定义基因集特征）；
     - 多后端 `Q04` 竞争（`linear_model_logcpm`、配对 `pydeseq2`、R `edgeR-QLF`、R `limma-voom`，由 [方法竞争引擎](roadmap/METHOD_COMPETITION_AND_BENCHMARK.md) 调度）；
     - `Q07`（`de_enrichment`，严格绑定同一 `Q04` 节点与实测基因全集背景）；
     - `R` 源绑定审阅草稿导出（`export_research_review`）与显式敏感性修订（`revise_research`）。
   - 兼容边界：原耦合路径 `population_features` / `population_comparison` 仅保留用于复现历史 `Q1` 联合多重检验家族，不作为 `R04` 新开发默认主路径。
   - 统计声明边界：当样本量不足以支撑 `Response × Time` 交互检验时（如 11 对完整配对样本），主声明严格限定于配对治疗期重塑，将交互项与机制归因显式保留在 `unanswered`。

2. **Tier-2 冻结扩展目录（Extended Catalog — `M3b` 结束前冻结变更）**：
   - 其余 `Q01/Q02/Q05/Q08–Q18` 保持现状代码与回归测试，**禁止继续横向新增 Q 适配器或功能**（包括不为 `Q16` 注册公共适配器）。
   - 不重开 83 项历史 QC/Preprocess 验收绑定或主线外 `docs/dev/API_TRIAGE.md` 清理。
   - `M3b` 不强制耦合 `raw counts → QC/PP → InputRegistry → research DAG`，继续基于经审计的公开计数矩阵与元数据溯源链执行。

---

## 4. 模块化工程架构与使用便利性（Package Modules, Not Loose Scripts）

`R` 与 `Q` **并非依靠零散外部 Python 脚本拼接**，而是已经实现为 `scLucid` Python 包内的统一核心子包 `scLucid.research`（[src/scLucid/research/](file:///Users/luye/Scripts/scLucid/src/scLucid/research)），在包内直接编排各领域模块（`scLucid.analysis`、`scLucid.tumor`、`scLucid.tools`）：

- **底层已实现的包内核心组件**：
  - 能力目录与调度：`catalog.py`、`adapters.py`、`runner.py`、`workflow.py`（36 个有界适配器、DAG 解析、端口/单位/角色校验）；
  - 溯源与不可变存储：`inputs.py`（`InputRegistry`，零拷贝绑定上游 H5AD/表格哈希）、`store.py`（内容寻址 `ArtifactStore` 与精确节点复用）；
  - 竞争、修订与审阅：`competition.py` / `competition_evaluation.py`、`feedback.py`（`revise_research`）、`review.py`（`export_research_review` / `read_research_review`）。
- **两层调用面规划（兼顾严格契约与科研上手便利）**：
  1. **机器/审计层（已有）**：显式 `research-v0.2` JSON 规格与 CLI（`python -m scLucid.research`），保证跨进程、跨审稿人的 100% 确定性复现与无隐式默认。
  2. **包内上层 Python 模块 API（`M1`–`M4` 补齐）**：在 `scLucid.research` 模块内提供轻量 Python 构造器（如规格 builder 与 `R04` 模板函数），让用户在 Notebook 或项目脚本中用约 15 行标准模块调用即可构造出与底层 JSON **100% 等价且通过全套门禁**的 `research-v0.2` 规格，无需手工编写近百行深层嵌套字典。

---

## 5. 锁定路线图与科学诚实门禁（Locked Roadmap）

详细任务、对照后端版本与盲态队列审计见 [M0 R04 Sprint Lock](roadmap/M0_R04_SPRINT_LOCK.md)：

| 阶段 | 时间窗口 | 核心交付 | 硬门禁 / 完成定义 |
| --- | --- | --- | --- |
| **G0 + M0-Lock** | 已完成（2026-12-08） | 远端同步、`sprint-r04-baseline` 标签、`M0_R04_SPRINT_LOCK.md`、盲态 `GSE123813` 仅元数据审计 | 门禁全绿；未下载/查看独立队列计数矩阵 |
| **Design Freeze & Cleanup** | 已完成（2026-12-10） | 本总纲、`A+B+C` 本地与归档清理 | 保留全部 `R04/GSE236581/Lee` 依赖；测试与 `mkdocs --strict` 全绿 |
| **M1 + M3a** | 第 2–3 周 | 1. 在 `run_pseudobulk_de_from_counts` 与 `Q04` 接入配对 `pydeseq2` + R `edgeR-QLF` / `limma-voom`；<br>2. 扩展合成零/混合备择基准验证经验 FDR；<br>3. 在 `GSE236581`（15 对 CRC）完成覆盖度/DE后端/T细胞亚群三轴消融（并评估包内简洁 Builder）；<br>4. **第 3 周 Go/No-Go 评审** | 所有合格配对后端通过受控经验 FDR 验证；若 `C2` 相对单工作流增量不足，**当场收窄为软件工程论文后再进 `M3b`** |
| **M3b** | 第 4–5 周 | 提交协议冻结标签 `m3b-r04-freeze-v1` → 流式拉取 `GSE123813` 计数（11 对 BCC `tcell_metadata` 宇宙）→ 一次性跑通 `R04` 全链 → 更新 `CLAIM_EVIDENCE_MAP.md` | 严格盲态；严禁事后调参或放宽阈值；完整保留 `no_association_detected` 与 `not_estimable` |
| **M3c / M4-Prep** | 第 6 周 | `C3` 轻量复用开销统计 + 论文图表-证据映射表 + `v0.2.0` 发布清单 | 不再横向加新 Q；直接转入论文组装 |

**不可逾越的科学红线**：未通过 `M3b` 前不得将任何 Q 的 `scientific_validation` 从 `NOT_EVALUATED` 升级；方法竞争引擎永不自动选择“赢家”；在 `m3b-r04-freeze-v1` 标签提交前严禁下载或读取 `GSE123813_bcc_scRNA_counts.txt.gz`。
