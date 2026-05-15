---
date: 2026-05-15
topic: Stage 2 structural precision screening
status: approved
supersedes: none
---

# Stage 2 设计文档：结构精筛

## 1. 目的与范围

### 1.1 目标

将 Stage 1 的 3940 条候选池收窄至 50–200 条高置信度结构拟态候选，供 Stage 3 复合物预测使用。核心手段：本地 Foldseek 三策略全交集 + TM-align 精确重算 + MMseqs2 人源同源过滤 + UHGG 肠道来源确认。

### 1.2 输入

- `results/stage1_online/candidate_pool.tsv`（3940 条，列：target_id, source_db, tm_score, organism, phylum, …）
- `data/refs/PDL1_full.pdb`、`PDL1_IgV.pdb`、`PDL1_interface.pdb`（Stage 0 产出）
- `config.yaml`（阈值来源）

### 1.3 输出

- `results/stage2/stage2_pool.tsv`（50–200 条，schema 见 §5）
- 各步骤中间文件全部保留，支持回溯

### 1.4 不覆盖

- Stage 3（Foldseek-Multimer + Boltz-2/Chai-1 + AF3 复合物预测）
- 亚细胞定位注释（Stage 3/4 后置）
- 最终 10 个候选评分（Stage 4）

---

## 2. 整体流程与数据流

```
Stage 1 pool (3940条)
  │
  ▼
[步骤 1] 下载候选结构文件
  ├── AFDB 1995条 → data/structures/afdb/AF-XXXXXX-F1.pdb.gz
  └── MGnify 1945条 → data/structures/mgnify/MGYP000xxxxx.pdb.gz
  │
  ▼
[步骤 2] 构建 Foldseek 本地数据库
  data/structures/{afdb,mgnify}/ → results/stage2/foldseek_db/candidates_db
  │
  ▼
[步骤 3] 三策略 Foldseek 搜索（prob ≥ 0.5）
  ├── query: PDL1_full.pdb      → results/stage2/foldseek_hits/hits_full.tsv
  ├── query: PDL1_IgV.pdb       → results/stage2/foldseek_hits/hits_IgV.tsv
  └── query: PDL1_interface.pdb → results/stage2/foldseek_hits/hits_interface.tsv
  │
  ▼
[步骤 4] 3-of-3 交集（AND 逻辑）
  results/stage2/foldseek_hits/intersection.tsv (~100–300条)
  │
  ▼
[步骤 5] TM-align 精确重算（vs full 和 vs IgV）
  results/stage2/tmalign/tmalign_scores.tsv
  筛选：TM-score vs full ≥ 0.5
  │
  ▼
[步骤 6] MMseqs2 人源同源过滤
  data/dbs/human_proteome.fasta（UniProt Human Reviewed ~20K）
  硬排除：E-value < 1e-10 AND identity > 30%
  软标记：identity 10–30% → hgt_candidate
  results/stage2/homology/human_hits.tsv
  │
  ▼
[步骤 7] UHGG 肠道来源确认（仅 MGnify 条目）
  data/dbs/uhgg_proteins.fasta（UHGG v2，~5 GB 压缩）
  命中条件：identity ≥ 90% AND coverage ≥ 80% → gut_confirmed=True
  未命中：gut_confirmed=False，标记 mgn_unresolved，保留不硬排除
  results/stage2/uhgg/uhgg_hits.tsv
  │
  ▼
[步骤 8] 合并输出
  results/stage2/stage2_pool.tsv
```

**计算环境**：Foldseek、TM-align、MMseqs2 在 WSL2 Ubuntu 下运行；Python 脚本在 Windows `.venv` 环境中通过 `subprocess` 调用 WSL，路径自动转换（`D:\path` → `/mnt/d/path`）。

---

## 3. 目录结构

```
PD_1_bacteria_screening/
├── data/
│   ├── refs/                          # Stage 0 已有
│   ├── dbs/                           # 新增
│   │   ├── human_proteome.fasta       # UniProt Human Reviewed
│   │   └── uhgg_proteins.fasta        # UHGG v2 全库蛋白（用户手动下载）
│   └── structures/                    # 新增：结构文件缓存
│       ├── afdb/
│       └── mgnify/
├── results/
│   ├── stage1_online/                 # 已有
│   └── stage2/                        # 新增
│       ├── foldseek_db/
│       ├── foldseek_hits/
│       │   ├── hits_full.tsv
│       │   ├── hits_IgV.tsv
│       │   ├── hits_interface.tsv
│       │   └── intersection.tsv
│       ├── tmalign/
│       │   └── tmalign_scores.tsv
│       ├── homology/
│       │   └── human_hits.tsv
│       ├── uhgg/
│       │   └── uhgg_hits.tsv
│       └── stage2_pool.tsv
└── scripts/
    ├── stage1/                        # 已有
    ├── stage2/                        # 新增
    │   ├── __init__.py
    │   ├── download_structures.py
    │   ├── build_foldseek_db.py
    │   ├── run_foldseek_3strategy.py
    │   ├── run_tmalign.py
    │   ├── filter_human_homology.py
    │   ├── filter_uhgg.py
    │   └── merge_stage2_pool.py
    └── utils/
        └── taxonomy.py                # Stage 1 已有，Stage 2 复用
```

---

## 4. 阈值体系

| 步骤 | 指标 | 阈值 | 理由 |
|---|---|---|---|
| Foldseek 三策略 | `prob` | ≥ 0.5 | 覆盖同折叠蛋白的保守阈值 |
| 三策略交集 | 全通过 | AND 逻辑（3-of-3）| 用户决策：最严格交集 |
| TM-align（vs full） | `TM-score` | ≥ 0.5 | 公认"同折叠"界线（Zhang & Skolnick 2004）|
| 人源同源硬排除 | E-value + identity | E-value < 1e-10 **且** identity > 30% | config.yaml 已锁定，CLAUDE.md 不可违背决策 |
| 人源同源软标记 | identity | 10%–30% | 保留 + `hgt_candidate` 注释（HGT 双轨原则）|
| UHGG 肠道确认 | identity + query coverage | ≥ 90% / ≥ 80% | MGnify 条目专用，未命中不硬排除 |

**注**：PDL1_interface.pdb（~22 残基）仅做 Foldseek prob 筛选，不运行 TM-align——片段过短，TM-score 无统计意义。TM-align 只针对 full 和 IgV 两个查询精算。

---

## 5. Stage 2 pool 输出 Schema

| 列名 | 类型 | 说明 |
|---|---|---|
| `target_id` | str | AFDB / MGnify ID |
| `source_db` | str | AFDB / MGnify |
| `tm_score_full` | float | TM-align vs PDL1_full（精确值）|
| `tm_score_igv` | float | TM-align vs PDL1_IgV（精确值）|
| `fs_prob_full` | float | Foldseek prob vs full |
| `fs_prob_igv` | float | Foldseek prob vs IgV |
| `fs_prob_interface` | float | Foldseek prob vs interface patch |
| `seq_identity` | float | Foldseek 序列同源性（最高值）|
| `aln_length` | int | 比对长度 |
| `organism` | str | 物种名（继承 Stage 1）|
| `phylum` | str | 菌门（继承 Stage 1）|
| `gut_confirmed` | bool/NA | UHGG MMseqs2 比对结果（MGnify 专用，AFDB=NA）|
| `human_homology` | str | `none` / `soft_hgt` / `hard_excluded` |
| `notes` | str | Stage 1 provenance + Stage 2 过滤注释 |

---

## 6. 边界情况与错误处理

### 6.1 结构下载

| 情况 | 处理 |
|---|---|
| AFDB 404 | 跳过，记入 `results/stage2/download_failures.tsv` |
| MGnify ESM Atlas 结构不可用 | 同上，标记 `structure_unavailable` |
| 已下载文件 | 跳过（断点续传），支持重跑 |
| 网络超时 | 指数退避重试 5 次，上限 30s（复用 taxonomy.py 模式）|

预期约 5–15% MGnify 条目无 ESM Atlas 结构。

### 6.2 MMseqs2 人源过滤的蛋白序列来源

- **AFDB 条目**（1995条）：通过 UniProt accession（从 target_id 提取）拉取 FASTA 序列，合并为 `candidates_afdb.fasta`
- **MGnify 条目**（1945条）：从下载的 PDB 文件提取 SEQRES 记录，合并为 `candidates_mgnify.fasta`
- 两者合并 → `results/stage2/homology/candidates_all.fasta`，送入 MMseqs2 easy-search

### 6.3 WSL 调用

```python
def wsl_run(cmd: list[str], **kwargs) -> subprocess.CompletedProcess:
    return subprocess.run(["wsl", "-e"] + cmd, check=True, **kwargs)
```

- 启动时检测 `wsl --status`，失败则提示安装 WSL2
- 路径转换：`Path("D:/foo") → "/mnt/d/foo"`
- 标准错误捕获，非零退出码抛出 `RuntimeError`

### 6.3 UHGG 数据库

`data/dbs/uhgg_proteins.fasta` 不在脚本内自动下载（文件过大，~20 GB 解压）。`filter_uhgg.py` 启动时检测文件，不存在则打印：

```
[ERROR] UHGG protein FASTA not found at data/dbs/uhgg_proteins.fasta
Download with:
  wget -c "http://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-gut/v2.0/uhgg_catalogue/all_proteins.faa.gz" -O data/dbs/uhgg_proteins.fasta.gz
  gunzip data/dbs/uhgg_proteins.fasta.gz
```

---

## 7. 成功标准

| 指标 | 目标 |
|---|---|
| Stage 2 pool 大小 | 50–200 条 |
| 菌门多样性 | ≥ 5 个不同门 |
| AFDB/MGnify 混合 | 两类来源都有候选 |
| 人源旁系物 | hard_excluded 条目不出现在最终 pool |
| TM-score vs full | pool 内所有条目 ≥ 0.5 |

如果 3-of-3 交集后幸存条目 < 30 条，向用户报告并建议将交集条件放宽至 2-of-3，不自动调整。

---

## 8. 时间估算

| 步骤 | 估算时间 |
|---|---|
| WSL2 + 工具安装（一次性）| 30–60 分钟 |
| 结构文件下载（~3–5 GB）| 1–3 小时（网络依赖）|
| Foldseek 建库 + 三策略搜索 | < 10 分钟 |
| TM-align 批量（~100–300 条）| 10–30 分钟 |
| MMseqs2 人源过滤 | 20–40 分钟 |
| UHGG MMseqs2 建库 + 搜索 | 1–2 小时 |
| **合计** | **~4–7 小时**（主要等待下载）|
