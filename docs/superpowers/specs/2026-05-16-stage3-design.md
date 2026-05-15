---
date: 2026-05-16
topic: Stage 3 complex prediction (Foldseek-Multimer prefilter -> Chai-1 batch -> AF3 validation)
status: approved
supersedes: none
locked_decisions:
  predictor: Chai-1 (batch) + Boltz-2 top10 (cross-validation)
  gpu_platform: Modal (L40S, $1.8/h)
  af3_path: AF3 web API first; switch to self-hosted if quota insufficient
  mgnify_recall: use strict-126 first; expand to uhgp-90 only if Stage 3 results show MGnify under-representation
  key_residue_scoring: chemical class (aromatic/charged/polar) tier
---

# Stage 3 设计文档:复合物预测

## 1. 目的与范围

### 1.1 目标

对 Stage 2 strict pool 126 candidates 做 PD-1 (Q15116 残基 34-150) 复合物预测,产出 ipTM/pTM 分数 + 界面分析,为 Stage 4 综合打分提供:
- ipTM ≥ 0.6 阈值通过的"功能性结合候选"
- 界面残基与 4ZQK PD-L1-PD-1 界面的重合度
- 候选侧 Y123 等价位(及其它 7 个关键残基)是否保守

### 1.2 输入

- `results/stage2/stage2_pool_gut_strict.tsv` (126 条:123 AFDB + 3 MGnify)
- 候选 PDB 结构 (`data/structures/{afdb,mgnify}/`) — Stage 2 已下载,MGnify PDB 已规范化
- PD-1 参考序列:UniProt Q15116 残基 34-150 (胞外段 IgV-like)
- PD-L1-PD-1 复合物金标准:PDB 4ZQK

### 1.3 输出

- `results/stage3/foldseek_multimer/prefilter.tsv` — 预筛得分(软排序,不硬过滤)
- `results/stage3/msa/<candidate>.a3m` — colabfold_search 限定细菌+古菌的 MSA
- `results/stage3/chai1_batch/predictions/<candidate>/` — Chai-1 复合物 PDB + JSON
- `results/stage3/chai1_batch/scores.tsv` — 每候选 ipTM/pTM/PAE 表
- `results/stage3/interface/` — 界面残基提取 + 对齐到 PD-L1 关键残基
- `results/stage3/af3_validation/<candidate>/` — top 25 的 AF3 复合物 + 置信度
- `results/stage3/stage3_pool.tsv` — 综合打分 + 通过 ipTM 阈值的候选

### 1.4 不覆盖

- Stage 4(综合加权打分 + 多样性约束 + 最终 10 个候选)
- 亚细胞定位注释(仍后置,Stage 4 做)
- 湿实验 protocol 模板

---

## 2. 整体流程与数据流

```
Stage 2 strict pool (126条)
  │
  ▼
[步骤 1] Foldseek-Multimer 预筛
  query=4ZQK (PD-L1-PD-1 复合物), target=候选+PD-1 假复合物
  输出:multimer prob 分(软排序,不过滤)
  │
  ▼
[步骤 2] MSA 生成 (colabfold_search 限定细菌+古菌)
  每候选独立 MSA,防 MSA 污染(CLAUDE.md trap #1)
  │
  ▼
[步骤 3] Chai-1 批量复合物预测 (云 GPU)
  输入:候选序列 + PD-1 ECD (34-150)
  输出:ipTM, pTM, PAE 矩阵, 复合物 PDB
  │
  ▼
[步骤 4] 界面分析
  - 提取 5Å 接触面残基
  - TM-align 候选到 PD-L1 (5JDS IgV) 做等价位映射
  - 计算 8 个关键残基 (Y56,E58,R113,M115,A121,D122,Y123,R125) 等价位的保守度
  │
  ▼
[步骤 5] Chai-1 ipTM 硬过滤 (≥ 0.6) → 估计 20-50 候选
  │
  ▼
[步骤 6] AF3 验证 (top 25 by Chai ipTM)
  开源 AF3 (Abramson et al. 2024) 或 AF3 web API
  │
  ▼
[步骤 7] 综合输出 stage3_pool.tsv
```

---

## 3. 工具与计算资源选型

### 3.1 复合物预测器选择

|工具|发布|每复合物耗时(L40S)|准确度|许可证|
|---|---|---|---|---|
|**Chai-1**|2024-10|~5-10 min|与 AF-Multimer 相当|Apache 2.0|
|Boltz-2|2025-01|~10-20 min|略高,小蛋白更好|MIT|
|AF-Multimer (本地)|2021|~30-60 min|baseline|Apache 2.0|

**默认选择 Chai-1**(速度优先,batch 友好),top 10 用 Boltz-2 复核。**需确认。**

### 3.2 GPU 平台

|平台|GPU|价格|备注|
|---|---|---|---|
|**Modal**|L40S|$0.0005/s ≈ $1.8/h|skill 已装,按秒计费,冷启动 ~30s|
|Runpod|L40S spot|~$0.40/h|更便宜但需抢|
|Lambda|H100|$1.99/h|快但贵|

**默认 Modal**(skill 完善,按秒计费灵活)。**需确认。**

### 3.3 MSA 工具

- **colabfold_search** (官方 colabfold 工具) + uniref30/colabfold_envdb 数据库
- 限定 taxid:细菌 (NCBI 2) + 古菌 (NCBI 2157) 避免人/真核污染
- 在 CPU/Modal 上跑,~3-5 min/序列

### 3.4 AF3 选项

- AF3 已于 2024 开源 (Abramson Nature 2024)
- 官方 web AF3 服务有 quota 限制
- 默认 **自部署开源 AF3 在 Modal**(top 25 候选,~4h/candidate on H100,总 $200);太贵则改 **AF3 web API** 走 Google quota。**需确认。**

### 3.5 预算估算

| 步骤 | 耗时 | 成本 |
|---|---|---|
| Foldseek-Multimer 预筛 | <1h CPU | ~$0 (本地) |
| MSA generation (126 × 4min) | ~8h Modal CPU | ~$2 |
| Chai-1 batch (126 × 8min L40S) | ~17h | ~$30 |
| 界面分析 | 1h CPU | ~$0 |
| AF3 top 25 (开源,H100) | ~100h | ~$200 |
| **合计(含 AF3 自部署)** | ~125h | **~$230** |
| **合计(AF3 走 web)** | ~125h | **~$35** |

**总成本由 AF3 选择主导。** 如不接受 $230,改用 AF3 web API(top 25 复合物,API quota 内可免费)。**需确认。**

---

## 4. 目录结构

```
PD_1_bacteria_screening/
├── data/refs/
│   ├── PDL1_IgV.pdb              # Stage 0 已有
│   ├── PDL1_full.pdb             # Stage 0 已有
│   ├── PD1_ECD.pdb               # 新增:Q15116 残基 34-150 AFDB AF-Q15116-F1 截断
│   ├── 4ZQK_complex.pdb          # 新增:PD-L1-PD-1 金标准复合物
│   └── 4ZQK_PD1_residues.txt     # 新增:PD-1 侧界面残基列表(8 个关键)
├── results/
│   └── stage3/
│       ├── foldseek_multimer/    # 步骤 1
│       ├── msa/                  # 步骤 2 (per-candidate .a3m)
│       ├── chai1_batch/
│       │   ├── predictions/      # 步骤 3 每候选一个子目录
│       │   └── scores.tsv        # 步骤 3 汇总
│       ├── interface/            # 步骤 4
│       │   ├── contacts.tsv
│       │   └── pdl1_equivalence.tsv
│       ├── af3_validation/       # 步骤 6
│       └── stage3_pool.tsv       # 步骤 7
└── scripts/
    └── stage3/
        ├── __init__.py
        ├── prepare_pd1_ref.py       # 截 PD-1 ECD
        ├── run_foldseek_multimer.py # 步骤 1
        ├── generate_msa.py          # 步骤 2 (colabfold_search)
        ├── run_chai1_batch.py       # 步骤 3 (Modal)
        ├── extract_interface.py     # 步骤 4
        ├── filter_iptm.py           # 步骤 5
        ├── run_af3_validation.py    # 步骤 6
        ├── merge_stage3_pool.py     # 步骤 7
        └── run_stage3_pipeline.py   # orchestrator
```

---

## 5. 阈值体系

| 步骤 | 指标 | 阈值 | 用法 |
|---|---|---|---|
| Foldseek-Multimer | prob | ≥ 0.5 | 软排序,不硬过滤 |
| Chai-1 | ipTM | ≥ 0.6 | 硬过滤(CLAUDE.md trap #3:小蛋白偏低,允许人工复核) |
| Chai-1 | pTM | ≥ 0.5 | 整体可信 |
| Chai-1 | PAE (界面平均) | ≤ 10 Å | 局部高置信 |
| 界面残基 | overlap with 4ZQK | ≥ 30% | 同结合面但允许部分偏移 |
| 关键残基保守 | 8 个关键位等价残基 | ≥ 3/8 化学性质相似 | 物理化学相容 |
| AF3 | ipTM | ≥ 0.7 | 高置信度 final |

---

## 6. stage3_pool 输出 Schema

| 列名 | 类型 | 说明 |
|---|---|---|
| target_id | str | 继承 Stage 2 |
| source_db | str | AFDB / MGnify |
| chai_iptm | float | Chai-1 ipTM (最佳模型) |
| chai_ptm | float | Chai-1 pTM |
| chai_pae_interface | float | 接触面平均 PAE (Å) |
| af3_iptm | float / NA | AF3 ipTM(若运行 top 25)|
| af3_ptm | float / NA | AF3 pTM |
| interface_residues | str | 候选侧 5Å 接触面残基(逗号分隔)|
| pdl1_equiv_residues | str | TM-align 对齐到 PD-L1 后的等价位 |
| key_residue_score | int | 8 个关键残基化学性质保守度计数 (0-8) |
| has_y123_equiv | bool | Y123 等价位是否芳香性(Y/F/W) |
| binding_mode | str | "canonical" / "alt" / "non-functional" |
| organism | str | 继承 Stage 2 |
| phylum | str | 继承 Stage 2 |
| gut_confirmed | bool/NA | 继承 Stage 2 |
| human_homology | str | 继承 Stage 2 |
| notes | str | Stage 2 provenance + Stage 3 quality flags |

---

## 7. 边界情况与陷阱

### 7.1 MSA 污染 (CLAUDE.md trap #1)

- **症状**:Chai-1/AF3 把 PD-L1 人源序列拉进 MSA,预测出"PD-L1 拟态"假阳性
- **防护**:colabfold_search 限定 `--db uniref30 + colabfold_envdb`,过滤 taxid=Bacteria(2)|Archaea(2157)
- **验证**:每个候选 MSA 抽前 50 hit 看物种,人/真核出现率应 < 1%

### 7.2 Chai-1 ipTM 小蛋白偏低 (CLAUDE.md trap #3)

- PD-1 ECD 117 残基 + 候选 ~150-300 残基 = 小复合物
- Chai-1/AF-Multimer ipTM 对小复合物经验性偏低 0.5-0.7
- 0.6 阈值是宽放的经验值;额外用界面残基重合度 ≥30% 作正交确认

### 7.3 AFDB-only 候选 vs MGnify (无 SEQRES)

- 123 AFDB 候选:有 UniProt sequence,colabfold_search 直接可用
- 3 MGnify 候选:用 `extract_sequence_from_atom` (Stage 2 加的函数) 从 PDB ATOM-CA 重建序列
- 两类候选走同一 MSA + Chai-1 流程

### 7.4 PD-1 多构象

- 4ZQK 中 PD-1 是结合态(IgV β-sheet 主导界面)
- 自由态 PD-1 (5GGS/5GGR) 局部不同(loop 灵活性)
- Chai-1 通常预测结合态(MSA 偏好 holo 构象)
- 若 ipTM 低且预测构象与 4ZQK 偏差大,记 binding_mode="alt" 不立即排除

### 7.5 计算资源 fallback

- 若 Modal 单候选 GPU 时间 >15min,改 batch 模式(多候选共享 GPU init)
- 若 AF3 自部署预算超 $50,改 web API
- 若 colabfold_search 太慢(>10min/seq),改用预计算的 UniRef30 chunks + mmseqs

---

## 8. 成功标准

| 指标 | 目标 |
|---|---|
| Chai-1 ipTM ≥ 0.6 通过数 | 20-50 |
| 菌门多样性(ipTM 通过) | ≥ 5 |
| Y123 等价位芳香性保守 | ≥ 5 候选 |
| AF3 ipTM ≥ 0.7 | ≥ 10 |
| MSA 污染率 | < 1% 人源 hit |
| 总成本 | < $50 (AF3 web) / < $250 (AF3 自部署) |

如果 Chai-1 ipTM 通过 < 5,向用户报告并考虑:
- (a) 降阈值至 0.55 (但提高界面 overlap 至 ≥40%)
- (b) 用 Boltz-2 batch 重跑(更适合小蛋白)
- (c) 回补 uhgp-90 扩大 MGnify 池

---

## 9. 时间估算

| 步骤 | 耗时 |
|---|---|
| Stage 3 spec + plan 审计 | 2-3 hours (本步骤) |
| 实现 + 测试 7 个脚本 | 1-2 days |
| Foldseek-Multimer 跑通 | 1 hour |
| MSA generation (126 candidates) | 4-8 hours (Modal CPU) |
| Chai-1 batch | 15-20 hours (Modal L40S) |
| 界面分析 + 等价位对齐 | 2 hours |
| AF3 验证 (top 25) | 4-100 hours (web vs 自部署) |
| 综合 + 输出 + 决策日志 | 2 hours |
| **合计** | **~3-7 days 含 GPU 计算等待** |

---

## 10. 决策点(用户已确认 2026-05-16)

1. ✅ **复合物预测器**:Chai-1 batch + Boltz-2 top10 复核
2. ✅ **GPU 平台**:Modal (按秒计费,skill 完善)
3. ✅ **AF3 路径**:AF3 web API 先试,quota 受限再切自部署
4. ✅ **MGnify 召回**:strict pool 126 先跑 Stage 3,看 ipTM 分布再决定是否回补 uhgp-90
5. ✅ **关键残基评分**:化学性质三档(芳香/带电/极性),粗粒度鲁棒
