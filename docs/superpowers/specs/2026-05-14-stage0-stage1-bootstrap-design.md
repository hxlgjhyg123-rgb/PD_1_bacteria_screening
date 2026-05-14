---
date: 2026-05-14
topic: Stage 0 bootstrap + Stage 1 online prescreen
status: approved-pending-review
supersedes: none
---

# Stage 0 + Stage 1 设计文档

## 1. 目的与范围

### 1.1 项目背景
检验假设：肠道共生菌是否进化出人 PD-L1 的结构拟态，通过结合宿主 PD-1 抑制肠道局部免疫、为自身定殖创造耐受。最终交付 10 个高置信度候选蛋白给湿实验组（SPR/共培养验证）。详见 `CLAUDE.md`。

### 1.2 本文档覆盖范围
- **Stage 0**：项目骨架、`config.yaml`、PD-L1 参考结构三件套、Tier 1 ground-truth 列表
- **Stage 1**：基于 cluster.foldseek.com 与 search.foldseek.com 的在线初筛 SOP、结果解析脚本、候选池合并入库

### 1.3 本文档不覆盖
- Stage 2（Foldseek 本地三策略并行 + MMseqs2 人源同源过滤）
- Stage 3（Foldseek-Multimer + Boltz-2/Chai-1 + AF3 复合物预测）
- Stage 4（综合打分 + 多样性约束 + 湿实验包）

这些阶段在 Stage 1 产出 `candidate_pool.tsv` 后，单独开新的 brainstorming 会话。理由：Stage 2-4 的多个参数（如本地 Foldseek 召回数、ColabFold 任务规模、ipTM 判读策略）依赖 Stage 1 的真实候选规模和分布。

## 2. 目录结构

```
PD_1_bacteria_screening/
├── CLAUDE.md
├── README.md
├── config.yaml
├── data/
│   ├── refs/
│   │   ├── 5JDS_full.pdb           # chain A 全胞外域
│   │   ├── 5JDS_IgV.pdb            # chain A 残基 19-127
│   │   ├── 5JDS_interface.pdb      # PD-1 5Å 接触面的 PD-L1 残基
│   │   └── prep_refs.py            # 生成上述三个 PDB 的脚本
│   └── tier1_groundtruth.tsv       # 已知 PD-L1 相关菌源蛋白
├── results/
│   └── stage1_online/
│       ├── cluster_foldseek/       # cluster.foldseek.com 原始下载
│       │   ├── raw_cluster_full.tsv
│       │   └── raw_cluster_IgV.tsv
│       ├── search_foldseek/        # search.foldseek.com 原始下载
│       │   ├── raw_search_full.tsv
│       │   └── raw_search_IgV.tsv
│       └── candidate_pool.tsv      # 合并产物（Stage 2 输入）
├── scripts/
│   ├── stage1/
│   │   ├── parse_foldseek_result.py
│   │   └── merge_candidate_pool.py
│   └── utils/
└── docs/
    ├── superpowers/specs/          # brainstorming 设计文档归宿
    └── decisions/                  # CLAUDE.md 决策日志的展开（每项决策单独 .md）
```

**原则**：Stage 2-4 的目录不预先创建。等到对应 spec 完成时再加，避免空壳目录混淆 pipeline 当前进度。

## 3. config.yaml schema

固化 CLAUDE.md 已锁定的、且 Stage 0/1 直接用到的参数。Stage 2/3 的 ipTM、本地 Foldseek 参数等延后写。

```yaml
references:
  pdb_pdl1: "5JDS"                # 全长 PD-L1 ECD（chain A）
  pdb_complex: "4ZQK"             # PD-1/PD-L1 复合物（界面提取来源）
  igv_residues: [19, 127]         # IgV 域范围（基于 UniProt Q9NZQ7 与 5JDS 对应）
  interface_distance_A: 5.0       # 提取界面残基的接触距离阈值
  pd1_key_residues: [56, 58, 113, 115, 121, 122, 123, 125]  # 4ZQK PD-1 链关键残基

human_homology_exclude:
  evalue_max: 1.0e-10             # 硬排除阈值
  identity_min_pct: 30            # 硬排除阈值
  # 注：被硬排除以外的人源同源命中仍保留并软标记（CLAUDE.md HGT 双轨原则）

diversity_constraint:
  min_phyla: 5
  min_subcellular_categories: 3

stage1:
  taxonomy_filter: "Bacteria"     # 主筛：保留细菌
  keep_archaea_flagged: true      # 古菌不剔除，单独标记保留（UHGG 含古菌；待人工决定）
  candidate_pool_schema:
    - target_id        # AFDB/MGnify/UniProt ID
    - source_db        # 来源数据库
    - query_type       # full | IgV
    - tool             # cluster | search
    - tm_score         # Foldseek 报告值（仅排序，非绝对阈值）
    - seq_identity
    - aln_length
    - organism
    - phylum
    - hit_rank         # 在原始结果中的排名
    - notes            # provenance 备注（如多查询命中）
```

## 4. PD-L1 参考结构三件套

### 4.1 设计动机
对应 CLAUDE.md "Foldseek 三策略并行 → 取交集"：全长、IgV 域、界面斑块各自做查询，交集提高特异性。Stage 1 用前两者，第三者（界面斑块）留到 Stage 2 做局部斑块搜索。

### 4.2 输入与产物
| 输出文件 | 来源 | 残基范围 |
|---|---|---|
| `PDL1_full.pdb` | AFDB AF-Q9NZQ7-F1 | 残基 19–238（mature ECD = IgV+IgC） |
| `PDL1_IgV.pdb` | 5JDS chain A | 残基 19–127（实验结构 1.7 Å） |
| `PDL1_interface.pdb` | 5JDS chain A | 在 4ZQK 中 5Å 内接触 PD-1 的子集，映射回 5JDS 编号 |

**为什么 full ECD 用 AFDB 而不是实验结构**：CHECKPOINT A 审计发现 5JDS 与 5O45 都是 IgV-only 截断结构（115 与 129 残基），不含 IgC。当前所有 PDB 中可获得的人 PD-L1 高分辨率结构基本都集中在 IgV。为了让"full vs IgV 双查询策略"真正提供两路独立信号，full 用 AFDB 预测全长 ECD（AFDB 对 ECD 区段 pLDDT 一般 >90）。

### 4.3 `prep_refs.py` 行为
1. 从 RCSB 下载 5JDS 和 4ZQK；从 AFDB 下载 AF-Q9NZQ7-F1
2. 从 AFDB 结构提取残基 19–238 → `PDL1_full.pdb`
3. 从 5JDS chain A 截取残基 19–127 → `PDL1_IgV.pdb`
4. 加载 4ZQK，按 COMPND 解析区分 PD-L1（chain A）与 PD-1（chain B，UniProt 残基 33-150 fragment）
5. 对 4ZQK PD-L1 链每个残基，检查是否有原子在 PD-1 任一原子 5Å 内 → 收集这些残基编号
6. 把 4ZQK 与 5JDS 的 PD-L1 链 Cα 对齐验证（同 UniProt 实体，应同编号），用 identity 映射界面残基到 5JDS
7. 从 5JDS chain A 提取上述残基 → `PDL1_interface.pdb`
8. **程序化断言**（失败 fail loud，不静默产出空 PDB）：
   - `PDL1_full.pdb` 残基数 200–220（mature ECD = 19-238 = 220 残基，允许 AFDB 截断少量）
   - `PDL1_IgV.pdb` 残基数 100–109（127 − 19 + 1，允许 5JDS 缺失少量末端）
   - `PDL1_interface.pdb` 残基数 8–25（5Å + 全原子接触下实测约 22）
   - 4ZQK→5JDS 对齐 RMSD < 2.0 Å（同蛋白合理范围）
9. 每个输出 PDB 文件头写明：来源 PDB/AFDB ID、提取残基范围、生成时间戳

## 5. Tier 1 ground-truth 列表

### 5.1 目的
小批量验证集，用来判断 pipeline 是否健康（能否 rediscover 文献已报告的细菌 PD-L1 相关候选）。**不**作为最终 10 个候选的子集，**只**作为 pipeline 自检工具。

### 5.2 `tier1_groundtruth.tsv` schema
| 列名 | 说明 |
|---|---|
| `uniprot_id` | 主键 |
| `organism` | 物种 |
| `phylum` | 菌门 |
| `source_citation` | 文献引用（DOI 或 PMID） |
| `evidence_type` | "structural" / "binding" / "functional" / "immunomodulatory" |
| `expected_in_stage1` | true/false：是否预期能被 Foldseek 在线搜索召回 |

### 5.3 填充规则
- **必含**：Akkermansia muciniphila Amuc_1100（CLAUDE.md 明确点名）
- **补充**：实施阶段做轻量文献检索，再加 4–6 条候选，纳入标准：
  - 菌源（古菌或细菌）
  - 已发表有 PD-L1 结构相似性 / PD-1 调节 / 肠道免疫调节相关性的证据
  - UniProt 上有可获取的结构或可被 AFDB 预测
- 具体 ID 不在本 spec 写死，由实施阶段产出 TSV 时记录到 `docs/decisions/tier1_selection.md`

## 6. Stage 1 在线初筛 SOP

### 6.1 流程
**手工提交 + 脚本解析合并**。在线工具无稳定 API，强行自动化收益低。

1. 浏览器上传 `5JDS_full.pdb` 到 `https://cluster.foldseek.com` → 下载 TSV → `results/stage1_online/cluster_foldseek/raw_cluster_full.tsv`
2. 同上传 `5JDS_IgV.pdb` → `raw_cluster_IgV.tsv`
3. 同两个文件提交到 `https://search.foldseek.com` → `raw_search_full.tsv`, `raw_search_IgV.tsv`
   - **不提交** `5JDS_interface.pdb`：界面斑块约 6–15 残基，对 Foldseek 全局搜索过短，留到 Stage 2 做斑块/局部对齐
4. `scripts/stage1/parse_foldseek_result.py`：
   - 输入：单个 raw TSV
   - 校验列数和 header（匹配预期 schema，不匹配则报错并打印实际 header）
   - 标准化字段名（不同网页工具的列名可能略有差异，比如 `target` vs `tname`）
   - 输出：标准化 TSV，列 = `target_id, raw_tm_score, seq_identity, aln_length, organism, source_db`
5. `scripts/stage1/merge_candidate_pool.py`：
   - 输入：4 个标准化 TSV
   - 按 `target_id` 去重合并；同一 target 在多个查询中命中时，所有 provenance（query_type + tool + rank + tm_score）聚合进 `notes` 字段
   - 应用 `taxonomy_filter: Bacteria`（基于 organism 字段查 NCBI Taxonomy；古菌单独标记保留，待人工决定是否纳入）
   - 输出：`results/stage1_online/candidate_pool.tsv`，schema 见 §3

### 6.2 关键约束
- **保留 singleton**：一个 target 只在一个查询/工具命中也保留。理由：CLAUDE.md "cluster.foldseek.com 漏 singleton" + singleton 往往是最新颖候选。
- **TM-score 不设硬阈值**：仅作排序参考。CLAUDE.md "Foldseek 的 TM-score 基于 3Di 是近似值"，硬阈值会过滤掉真候选。Stage 2 会用 US-align 重算精确值。
- **保留原始下载**：raw TSV 永不删除，仅追加。任何阶段都要可回溯。

## 7. 数据流

```
Stage 0:
    RCSB(5JDS, 4ZQK) ──prep_refs.py──→ {full, IgV, interface}.pdb
    CLAUDE.md 决策   ──人工填写──→ config.yaml
    文献检索         ──人工填写──→ tier1_groundtruth.tsv

Stage 1:
    full.pdb + IgV.pdb
       ├─手动上传→ cluster.foldseek.com → raw_cluster_*.tsv
       └─手动上传→ search.foldseek.com  → raw_search_*.tsv
                                  │
                       parse_foldseek_result.py
                       （校验 schema, 标准化字段）
                                  │
                       merge_candidate_pool.py
                       （去重合并, 应用 taxonomy_filter, 聚合 provenance）
                                  │
                          candidate_pool.tsv  →  Stage 2 输入
                                  │
                       Tier1 rediscovery 自检
                       （人工 + 脚本：检查 Amuc_1100 是否命中）
```

## 8. 决策点与成功标准

### 8.1 强制人工卡点（不可跳过）
**卡点 A：`prep_refs.py` 完成后**
- 用户在 PyMOL 中目检三个 PDB：
  - IgV 域起止残基对不对
  - 界面残基集合是否合理（不应包含远离 PD-1 接触面的残基）
- 通过后才进 Stage 1

**卡点 B：`candidate_pool.tsv` 生成后**
- 用户复核 Tier 1 rediscovery 报告
- 决定是否进 Stage 2，或是否需要调整 Stage 1 参数（如换浏览器查询参数、补充查询）

### 8.2 Stage 1 成功标准
**Tier 1 rediscovery 标准已根据文献现实修订**：直接 PD-L1 结构拟态在文献中尚未报道（这是本项目的新颖性来源），所以 Tier 1 候选不能强制全部命中，只能做"至少捕获一个 Ig-fold 同源信号"的弱 sanity check。

- ✅ **Tier 1 ground-truth 中至少 1 个候选出现在 `candidate_pool.tsv` 中**：必要条件。0 个命中 → 跨界 Foldseek 灵敏度可能不足，先 debug 不进 Stage 2。详见 `docs/decisions/tier1_selection.md`。
- ✅ `candidate_pool.tsv` 行数在 200–5000 之间：
  - < 200：查询参数或工具有问题，需排查
  - \> 5000：噪声过多，Stage 2 需在本地用更严的预过滤
- ✅ 候选覆盖至少 3 个不同菌门：多样性的早期信号（不达标也可进 Stage 2，但要标记风险）

### 8.3 失败处理
任何成功标准未满足时，先暂停，写 `docs/decisions/stage1_debug_<date>.md` 记录症状和假设，再决定下一步。**不**为了向前推进而默默放宽标准。

## 9. 与 CLAUDE.md 已锁决策的一致性

| CLAUDE.md 决策 | 本 spec 对应 |
|---|---|
| 不预设菌属，全 UHGG 范围搜索 | Stage 1 `taxonomy_filter: Bacteria`，不按菌属过滤 |
| 三策略并行后取交集 | Stage 0 产出三件套；Stage 1 用前两者，Stage 2 加界面斑块 |
| 亚细胞定位后置 | Stage 1 不做定位过滤 |
| 人源同源硬排除 + 软标记 | Stage 1 不过滤人源；阈值固化在 `config.yaml` 供 Stage 2 使用 |
| 候选池保留以便回溯 | raw TSV 永不删除；卡点 B 强制复核 |
| 先 Tier 1 小批量跑通 | Stage 1 自检以 Amuc_1100 rediscovery 为必要条件 |

## 10. 风险与未解决项

| 风险 | 缓解 |
|---|---|
| 网页工具 TSV 列名变动 | `parse_foldseek_result.py` 严格校验 header，失败 fail loud |
| 5JDS 与 4ZQK 残基编号差异 | `prep_refs.py` 第 6 步显式做对齐并验证残基映射 |
| Foldseek 在线工具的 AFDB 版本可能落后于当前 UHGG | 卡点 B 复核 Amuc_1100 时若未命中，需评估是否数据库覆盖问题，再决定补 Stage 2 本地搜索是否提前 |
| Tier 1 列表只有 Amuc_1100 一个明确候选 | 实施阶段补文献检索，结果写入 `docs/decisions/tier1_selection.md` |

未解决项（推迟到后续 brainstorming）：
- Stage 2 本地 Foldseek 数据库选择（AFDB-cluster vs MGnify vs 自建 UHGG）
- Stage 3 复合物预测的云 GPU 任务分配
- Stage 4 综合打分的权重

