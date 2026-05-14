# CLAUDE.md

## 项目

从UHGG肠菌蛋白组中筛选**10个高置信度PD-L1分子拟态候选蛋白**，交付湿实验验证。

**核心假设**：肠道细菌可能进化出模拟人PD-L1的蛋白，通过结合宿主PD-1抑制肠道免疫微环境、利于自身定殖。该机制在病毒中已被验证（γ-herpesvirus编码功能性PD-L1同源物），但在细菌中尚未系统性筛选过。

## 不可违背的设计决策（已与PI对齐）

| 决策 | 选择 | 理由 |
|---|---|---|
| 搜索范围 | 全范围UHGG肠菌，不预设菌属 | 避免认知偏差 |
| 结构相似性 | 多策略并行后取交集（IgV域 + 全长 + 界面斑块） | 提高特异性 |
| 亚细胞定位 | **后置**注释而非前置过滤 | 防止丢失分泌蛋白和OMV蛋白 |
| 功能相似性 | **必须**通过AF-Multimer/AF3复合物预测验证 | 结构相似 ≠ 结合 |
| 人源同源过滤 | 硬排除 E-value<1e-10 且 identity>30%；其余保留并软标记 | 防假阳性但保留HGT真候选 |
| 计算资源 | 无本地GPU，用云GPU（Runpod/Lambda）+ AFDB预测结构 | 成本约束 |

任何对上述决策的修改必须先与用户确认。

## Pipeline四阶段

1. **在线初筛**：cluster.foldseek.com + search.foldseek.com 用PD-L1建立先验候选池
2. **结构精筛**：Foldseek三策略并行 → 交集 → MMseqs2过滤人源同源
3. **复合物预测**：Foldseek-Multimer预筛 → Boltz-2/Chai-1批量 → AF3 Top候选验证
4. **综合打分**：加权打分 + 多样性约束 → 最终10个候选 + 完整湿实验包

执行细节（目录结构、脚本组织、具体命令、阈值数值）由Claude Code和用户在过程中协商决定，写入项目内的 `config.yaml`、README或脚本注释。

## 参考与关键残基

- **PD-L1**：UniProt Q9NZQ7，PDB 5JDS（全长胞外域），IgV域 = 残基19-127
- **PD-1**：UniProt Q15116，胞外段 = 残基34-150
- **复合物金标准**：PDB 4ZQK
- **PD-1结合的关键界面残基**（来自4ZQK）：Y56, E58, R113, M115, A121, D122, **Y123**, R125
  - Y123是公认的关键残基，候选若在等价位置具备芳香性侧链应加分

## 领域陷阱（必读）

### 计算层面
1. **MSA污染**：细菌蛋白做AF-Multimer/AF3时，用大NR数据库可能引入人源污染——推荐用colabfold_search限定细菌+古菌。
2. **Foldseek的TM-score是近似值**（基于3Di），正式报告时用US-align或TM-align重算精确值。
3. **AFDB对UHGG MAG覆盖不全**：未注释的MAG蛋白可能没有预测结构，需在云GPU上用ColabFold补预测。
4. **Cluster级搜索漏singleton**：cluster.foldseek.com会漏掉单例蛋白，而单例往往是最新颖的候选。

### 科学层面
1. **结构相似 ≠ 结合，结合 ≠ 功能性抑制**：AF3只预测结合，是否真的抑制PD-1信号通路是湿实验的核心问题，不要在计算阶段过度承诺。
2. **人源同源过滤的双刃剑**：HGT可能让细菌真获得了PD-L1样基因，这种情况下"高同源"反而是真阳性信号。所以是"硬排除+软标记"双轨，而非一刀切。
3. **AF-Multimer的ipTM有scale偏差**：对小蛋白-小蛋白复合物ipTM普遍偏低，0.6阈值是经验值，必要时人工复核界面。

### 多样性约束
最终10个候选必须：
- 至少跨5个不同的菌门/纲
- 至少3个不同亚细胞定位类别
- 包含三类来源：已知免疫相关菌（Akkermansia/Bifidobacterium/Fusobacterium等）3-4个；含Big/Ig域的表面分泌蛋白3-4个；高分但功能未知的MAG蛋白2-3个

## 协作约定

**Claude Code应主动做**：根据当前阶段判断下一步任务、提出脚本组织方案、写代码并解释设计权衡、发现陷阱时停下来提示用户。

**Claude Code应停下来确认**：修改任何"不可违背设计决策"前；删除中间候选池（任何阶段的候选池都要保留以便回溯）；判读ipTM等指标是否"通过"时（按config阈值，不灵活解释）；湿实验protocol只生成模板，由实验员定稿。

**开发顺序建议**：先用Tier 1的已知免疫相关菌小批量跑通pipeline（验证能rediscover文献已报告的候选，如Akkermansia Amuc_1100），再扩展到全UHGG。

## 关键参考

- AFDB Cluster + 人菌结构相似性：Barrio-Hernandez et al. *Nature* 2023
- Foldseek：van Kempen et al. *Nat Biotechnol* 2024
- Foldseek-Multimer：bioRxiv 2024.04.14.589414
- Plasmodium-human mimicry方法学先例：bioRxiv 2023.02.08.527763
- 病毒PD-L1同源物（先例证明可行）：De Sousa Linhares et al.
- UHGG：Almeida et al. *Nat Biotechnol* 2021

## 决策日志

记录会话间需要传递的设计变更（保留最近10条）：

- [2026-05] 项目启动，确认四阶段pipeline设计
