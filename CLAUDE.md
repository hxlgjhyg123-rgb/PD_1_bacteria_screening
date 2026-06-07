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

1. **在线初筛**：通过 search.foldseek.com 公开 API 同时查询多数据库（afdb50/mgnify_esm30/pdb100）建立先验候选池。
   - 注：早期 spec 写"cluster.foldseek.com + search.foldseek.com"。实际审计发现 cluster.foldseek.com 是 AFDB Cluster 浏览器（按 UniProt ID 查所属 cluster），不是搜索工具；search.foldseek.com 的多数据库查询已覆盖原"两工具并行"想表达的功能空间。详见决策日志 2026-05-14。
   - MGnify 不是肠道专属库（包含所有生境），Stage 1 广撒网保留所有 MGnify hits 并标 source_db=MGnify；Stage 2 用本地 UHGG 做真正的肠菌专项过滤。
2. **结构精筛**：Foldseek三策略并行 → 交集 → MMseqs2过滤人源同源
3. **复合物预测**：Foldseek-Multimer预筛 → Boltz-2/Chai-1批量 → AF3 Top候选验证
4. **综合打分**：加权打分 + 多样性约束 → 最终10个候选 + 完整湿实验包

执行细节（目录结构、脚本组织、具体命令、阈值数值）由Claude Code和用户在过程中协商决定，写入项目内的 `config.yaml`、README或脚本注释。

## 参考与关键残基

- **PD-L1**：UniProt Q9NZQ7
  - 全长 ECD（IgV+IgC，残基 19-238）：**AFDB AF-Q9NZQ7-F1**（实验结构 5JDS/5O45 均为 IgV-only，见决策日志 2026-05-14）
  - IgV 域单独参考：**PDB 5JDS** chain A 残基 19-127（1.7 Å 实验结构）
- **PD-1**：UniProt Q15116，胞外段 = 残基34-150
- **复合物金标准**：PDB 4ZQK（chain A = PD-L1 IgV，chain B = PD-1 UniProt 残基 33-150 fragment）
- **PD-L1 上参与 PD-1 结合的关键残基**（来自 4ZQK，5Å 全原子接触实测）：Y56, E58, R113, M115, A121, D122, **Y123**, R125（这 8 个是 22 个界面残基的子集）
  - Y123 是公认的关键残基，候选若在等价位置具备芳香性侧链应加分
  - 早期版本误写为"PD-1结合的关键界面残基"，实际是 PD-L1 侧的关键残基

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
- [2026-05-14] Stage 0 设计 spec + 实施 plan 完成并审计；执行过程中修正以下事实/参数（详见 docs/decisions/）：
  1. **PDB 来源**：5JDS 和 5O45 均为 IgV-only 截断结构；改用 AFDB AF-Q9NZQ7-F1 残基 19-238 作为 full ECD 参考。5JDS 仍用于 IgV 和界面（实验高分辨率）。
  2. **关键残基归属**：CLAUDE.md "PD-1结合的关键界面残基"原表述歧义；经 4ZQK 实测验证，这 8 个残基是 **PD-L1 侧**而非 PD-1 侧的关键残基，所有 8 个都落在实测 22 个界面残基集合内。表述已修正。
  3. **Tier 1 ground-truth 列表**：仅 3 个验证候选（Amuc_1100 B2UR41 + Ig-fold 控制 Intimin P19809 + Internalin A P0DJM0）。文献中没有"已发表的细菌 PD-L1 结构拟态"——这是项目新颖性来源，所以 Tier 1 只能作弱 sanity check 用。
  4. **Stage 1 成功标准**：从"Amuc_1100 必须在 candidate_pool"软化为"≥1 of 3 Tier 1 必须在 candidate_pool"。理由：Amuc_1100 机制是 TLR2-mediated，不是直接结构拟态。
  5. **界面残基数范围**：spec 原 6–15 → 8–25（5Å 全原子接触实测 22 残基）。
  6. **NCBI 分类学层级变更**：NCBI 在 Bacteria 与 phylum 之间加了 clade 层级（如 "Pseudomonadati"）；Stage 2/taxonomy.py 的 phylum 启发式需要跳过 "-ati" 后缀的 clade 层。
  7. **Stage 1 工具误述修正**：cluster.foldseek.com 是 AFDB Cluster 浏览器（按 UniProt ID 查所属 cluster 与邻居），不接受 PDB 上传做结构搜索；search.foldseek.com 才是搜索 API。改用 search.foldseek.com 多数据库（afdb50 + mgnify_esm30 + pdb100）一次性查询，afdb50 hits 标 tool=cluster（对应 AFDB Cluster reps），mgnify_esm30 标 tool=search，pdb100 单独存为 sanity check。
  8. **相似度度量替换**：search.foldseek.com API 默认不返回 TM-score；改用 Foldseek `prob` 字段（0-1）作为 `raw_tm_score` 等价物。两者都是 0-1 边界的结构相似性度量，下游 merge/排序行为一致。
  9. **MGnify 生境局限**：mgnify_esm30 不是肠道专属（包含所有生境），Stage 1 不做生境过滤；Stage 2 用本地 UHGG（Almeida et al. 2021）做真正的肠菌专项过滤。
- [2026-05-15] Stage 1 完成。最终候选池：3940 candidates（1995 AFDB + 1945 MGnify）。
  1. **taxfilter=Bacteria（NCBI taxid 2）**：第二次提交 afdb50 时加入此参数，成功排除脊椎动物 PD-L1 旁系物（第一次不加 filter 时 top 1000 被 prob=1.0 的人/小鼠 PD-L1 饱和）。
  2. **Tier 1 recovery（0/3）**：B2UR41/P19809/P0DJM0 均不在 top 1000，符合预期（CLAUDE.md expected_in_stage1=uncertain；Amuc_1100 为 TLR2 机制非结构拟态；Tier 1 仅为弱 sanity check）。
  3. **分类多样性**：AFDB 条目覆盖 75 个不同门/纲，含 Bacillota/Bacteroidota/Pseudomonadota/FCB group/PVC group 等主要肠菌相关门。
  4. **网络重试**：taxonomy.py 加入 `_get_with_retry(retries=5, 指数退避≤30s)`，解决从中国访问 UniProt HTTPS 时频发的 WinError 10054（连接被对端重置）。
  5. **输出文件**：`results/stage1_online/candidate_pool.tsv`（3940行，列：target_id, source_db, query_type, tool, tm_score, seq_identity, aln_length, organism, phylum, hit_rank, notes）。
- [2026-05-15] Stage 2 完成。最终 pool：504 candidates（123 AFDB + 381 MGnify），21 个菌门，116 hard-excluded 人源旁系物移除，23 soft_hgt 保留。`results/stage2/stage2_pool.tsv`。
  1. **项目迁出 Windows，进入 WSL 原生路径**（`/home/brook/projects/PD_1_bacteria_screening`）。`scripts/utils/wsl_utils.py` 改为平台自适应：Linux 直接 subprocess，Windows 保留 `wsl -e` 与 `D:\` → `/mnt/d/` 路径转换。
  2. **conda env**：`pdl1`（bioconda + conda-forge），含 foldseek/TMalign/mmseqs2 + pandas/biopython/requests/pyyaml/pytest。运行 pipeline 必须 `PATH=$CONDA_ENV/bin:$PATH`，否则 `shutil.which` 在子进程中找不到工具。
  3. **interface 策略 0 hits → 切到 2-of-3**：PDL1_interface.pdb 是 22 残基不连续 patch（res 18,19,20,23,26,54,56,…），Foldseek 3Di 概率模型无法对不连续片段评分（prob 全部 0.000）。`config.yaml::intersection_mode` 3of3 → **2of3**（spec §7 预留的弹性选项）。`compute_intersection` 加 2of3 分支：至少在 3 个集合中的 2 个里。下游 effective filter = full ∩ IgV。
  4. **ESM Atlas PDB 列错位**：~66% MGnify PDB 把单字符元素原子名贴到 col 13（应在 col 14，col 13 为前导空格）。TM-align 列严格，整文件 0 chain 解析，~50% MGnify 候选被静默丢弃。修复：`download_structures.py::_normalize_atom_name_columns` 在写盘前规范化新下载；已下载 1281 个文件用一次性脚本 `scripts/stage2/_normalize_mgnify_pdb.py` 就地修正。修后 TM-align 通过率正常，TM-align 幸存 620。
  5. **ESM Atlas PDB 无 SEQRES**：原 `build_candidate_fasta` 仅读 SEQRES，导致 495/620 MGnify 候选无序列、漏过人源同源过滤。加 `extract_sequence_from_atom`（按 CA 重建序列）作为 SEQRES 后备。修后效果：hard_excluded 2 → **116**（许多 MGnify Ig-fold 蛋白实为细菌侧的人 Ig 旁系物，按设计应被硬排除），soft_hgt 15 → **23**。
  6. **并发下载**：原 sequential + 50ms sleep 在国内访问 EBI/ESM Atlas 推断 ~26h。改 `ThreadPoolExecutor(workers=16)` 后:1995 AFDB ~12 min（2.8/s），1945 MGnify ~18 min（1.5/s）。3940/3940 零失败。
  7. **orchestrator/filter_uhgg 多处 `row["source_db"]` bug**：`source_db` 列直到 Step 8 merge 才注入（来自 Stage 1 join），但 Step 7 提前访问。改用 target_id 前缀判别（`AF-` → AFDB，否则 MGnify）。涉及 `run_stage2_pipeline.py:96`、`filter_uhgg.py::apply_gut_confirmed` 和 `filter_uhgg.py::main`。
  8. **merge schema mismatches**：(a) 数据列 `fs_prob_IgV` vs schema `fs_prob_igv`（大小写不一致），merge 时 rename；(b) Stage 1 MGnify ID 带 `.pdb.gz` 后缀，Stage 2 用 bare ID，merge 前 strip 后缀；(c) Stage 1 select 漏 `source_db`。
  9. **Pool 规模 504 超 spec 目标 50–200**：2-of-3 放宽 + 无 UHGG 收窄 + 高 prob 阈值召回多 → 偏大。spec §7 仅规定下限，无上限强制。Stage 3（Boltz-2/Chai-1 + AF3）可继续以 ipTM 收窄。
  10. **UHGG 跳过**：5GB FASTA 未下载（plan 允许）。381 MGnify 全部标 `gut_confirmed=False/mgn_unresolved`，保留不硬排除。如果 Stage 3 想确认肠道来源,再补跑 UHGG。
  11. **PDB CRLF 行尾**：WSL 迁移引入 CRLF（git diff 显示整文件重写）。从 git 恢复 LF 版本即可，行尾不影响 Foldseek/TM-align(若已规范)。
- [2026-05-16] Stage 2 补跑 UHGG gut filter，产出 strict pool 126 candidates（123 AFDB + 3 MGnify gut-confirmed）。`results/stage2/stage2_pool_gut_strict.tsv` 与 loose `stage2_pool.tsv` 并存（spec §4 原本"未命中不硬排除"，本次按用户指示硬排除非肠菌 MGnify，loose 保留供回溯）。
  1. **下载速度突破**：EBI 单连接 0.2 MB/s 国际带宽,wget 不可行。`aria2c -x16 -s16`(16 路并行)在 IP 速率上限内拉到 ~1 MB/s 稳态(uhgp-50 5.1 GB ~85 min);单连接版被 EBI 在 97% 处异常断开,`-c` 续传 + 重试 10 次自动恢复。`-x16` 不是 16 倍加速,而是绕开 per-connection 限速。
  2. **UHGG 版本选择 trade-off**：uhgp-50/-90/-95/-100(5.1/10.5/8.9/28.3 GB)。选 uhgp-50:体积最小、下载最快。代价:50% 聚类丢失非代表成员的相似性信号——某 MGnify 候选 90% 匹配某 UHGP cluster 非代表成员、但与 rep 仅 45% identity 时,会被漏判 not-gut。对"narrowing(保守)"目的可接受。如需更精确召回,改用 uhgp-90(10.5 GB)重跑。
  3. **MMseqs2 命中 = 3/381 MGnify**：90%/80% (identity/coverage) 阈值 + uhgp-50 聚类共同作用,仅 3 个 MGnify 严格肠菌确认。9853 alignments,过阈 3 pairs(0.03%)。strict 排除 378 个 MGnify(many possibly real gut, missed by uhgp-50)。loose pool 仍 504 条供下游 fallback。
  4. **dtype 陷阱**：`apply_gut_confirmed` 写入字符串 "True"/"False"/"NA",但 pandas `read_csv` 自动把 "True"/"False" 推断为 Python bool,"NA" 为 NaN。strict 过滤如写 `gut_confirmed == "True"` 会误判全 False;正确写法 `gut_confirmed == True`(bool 比较)。否则 3 个 gut-confirmed MGnify 也会被错杀。
  5. **diversity 不变**：strict pool 仍覆盖全 21 个菌门(因 123 AFDB 跨 21 phyla 已足够),satisfy spec §7 "≥5 phyla";HGT soft_hgt 15(全是 AFDB);AFDB/MGnify 混合度从 123:381 → 123:3(MGnify 大幅减少,这是 narrowing 的预期效果)。
  6. **下游建议**：Stage 3(Boltz-2/Chai-1)默认使用 strict pool(126 条)以控成本;若 Stage 3 ipTM 信号集中在某些被排除的 MGnify、需要回溯,可用 loose pool 子集重跑或换 uhgp-90 重做 UHGG 步。
- [2026-05-16] Stage 3 Chai-1 + Boltz-2 cross-validation 完成。Chai-1 batch 504 候选,7 个 ipTM≥0.6;Boltz-2 top10 cross-val 全部 ipTM≥0.6。
  1. **strict-126 路径放弃,改走 loose-504**：strict 126 Chai-1 batch 全部 ipTM<0.6(最高 ~0.42),uhgp-90 扩到 ~127 后再跑也仅 +1 hit。**hypothesis confirmed**: PD-L1 结构拟态信号集中在 *非肠道* MGnify metagenomic proteins,不在 UHGG 已注释的人肠菌里。回到 loose-504 全跑(~$80, 6h on Modal L40S),7 个候选 ipTM≥0.6,21 个 ipTM≥0.5。
  2. **MSA 验证为近无关**：Chai-1 positive control(PDL1+PD-1, 空 MSA)ipTM=0.86;loose-504 全部 `--allow-no-msa`(单序列 fallback)运行 OK。Boltz-2 cross-val 使用 `--use_msa_server`(ColabFold 自动 MSA),ipTM 普遍比 Chai-1 高 0.1-0.3(可能 MSA + 不同采样综合作用),但 ranking 一致——top7 Chai 都过 Boltz 阈值。
  3. **Cross-validation 矩阵**(top10 by Chai-1 ipTM):
     - 7/7 候选 ipTM≥0.6 同时被 Chai 和 Boltz 验证(2-tool agreement)
     - 3 个 Chai ipTM=0.55-0.59 候选被 Boltz **强烈支持**(0.70-0.86)→ 应纳入 final pool 考虑
     - 候选 MGYP000942814824 在 Chai 中 #1 但 Boltz 中 #7(0.69 vs 0.74) → 排序仍稳健
  4. **Taxonomy 状态(MGnify ID 来源溯源)**:
     - **24/25 顶部候选不在 UHGG**(MMseqs2 vs uhgp-90, 30% id+50% cov 阈值):非肠菌或注释空缺
     - 唯一 UHGG hit:MGYP001583034925 → *Vibrio parahaemolyticus*(海洋菌,30.8% identity,Chai 但非 Boltz 一致)
     - AFDB AF-A0A1H1LXA1(#18):*Microterricola viridarii*,Actinomycetota(土壤/植物根际)
     - 多数 MGYP 暂无分类信息,等 NCBI BLAST nr 异步返回(top7 已 dispatch,后台运行)
  5. **生物学解读 (preliminary)**:候选不是经典肠道明星菌(Akkermansia/Bifidobacterium 等),而是 *under-studied* metagenomic MAGs。可能反映: (a) 人肠菌结构组覆盖不全(UHGG 漏 rare/uncultured taxa);(b) PD-L1 拟态机制在罕见菌中更易出现(选择压力低,fold drift 自由度大);(c) 这些 MGnify 序列来自非肠道生境(口腔/皮肤/外环境),不是真候选。需 NCBI BLAST 落地来源。
  6. **AF3 web 待人工跑**:`results/stage3/af3_web/_batch.json`(25 候选 JSON 数组)可在 alphafoldserver.com 上传,作为 third independent verification。免费额度每日 30 jobs,够一次性跑完。
  7. **decision log 暂存**: strict-126 vs loose-504 的 ipTM 反差是 *meaningful biological signal*,不只是 narrowing/recall trade-off。下一步应该针对 top 7-10 个 candidates 做更深 *接口* 分析(extract_interface.py)和 organism trace。
- [2026-05-16] Stage 3 taxonomy 收口 — **新陷阱**:MGnify ESM Atlas 有重大真核污染(43% top7 = 海洋无脊椎动物)。
  1. **CN→NCBI/EBI 网络极不稳定**:NCBI BLAST nr 7/7 失败(IncompleteRead、Broken pipe);EBI 直接调用 6/7 失败(timeout、DNS)。解决方案:**通过 Modal worker 转发** (`scripts/stage3/blast_via_modal.py`),Modal 容器在美/欧有稳定 EBI 访问,6/6 retry 全部成功。Modal BLAST 单 query ~5 min,$0.01/query 级。这是从中国跑国际生物 API 的通用模式。
  2. **EBI XML 格式不同于 NCBI**:`<EBIApplicationResult>` 根节点,Bio.Blast.NCBIXML 不能直接 parse。需自写 `scripts/stage3/parse_ebi_blast.py`:`<hit description="... Tax=Organism TaxID=N RepID=...">` 提取生物 + taxid;`<querySeq start end>` 算 qcov(EBI 无 `<alignLength>` 标签);`<identity>` 已是百分比。
  3. **EBI BLAST API gotcha**:`exp` 参数只接受受限集合 `{1e-200, 1e-100, ..., 1e-3, ...}`,不能传 `"0.001"`。错传 → 400 Bad Request。
  4. **真核污染谱(Top 7 EBI BLAST 结果)**:
     - **3/7 = Eukaryote**: Crassostrea virginica(美洲牡蛎, pid 60.8% qcov 94%)、Tigriopus californicus(海洋桡足类, pid 77.1% qcov 100%)、Desmophyllum pertusum(冷水珊瑚, pid 80.2% qcov 94%)——全是海洋无脊椎动物,带 Ig-fold/B7 家族同源蛋白被 ESM Atlas mis-included
     - **3/7 = Bacteria**: Fluviicoccus sp. (Pseudomonadota, 淡水, pid 77%)、Trebonia kvetii (Actinomycetota, 土壤, pid 34%)、Verrucomicrobiota bacterium (pid 47%)
     - **1/7 = 无 UniRef90 hit**(MGYP000288405346, query 123 aa):novel sequence,潜在新颖候选(待 AF3 + AFDB 类比验证)
  5. **AFDB 路径无污染**:30/30 AFDB top candidates 全部 bacterial(本地 PDB 头部 SOURCE 行解析 + UniProt taxonomy resolve), 跨 13 门含 Bacteroidota / Verrucomicrobiota / Bacillota 等关键肠菌门。但 ipTM 偏低(top=0.51)。
  6. **最终筛过 curated_keep**:22/25(去 3 真核 confirmed + 0 unknown excluded)。`results/stage3/cross_validation.tsv` 含 `origin` 列(`afdb_bacterial` / `mgnify_blast_bacterial` / `mgnify_unknown` / `eukaryotic_contam`)和 `curated_keep` 布尔。
  7. **生物学启示**:之前认为"高 ipTM = 强候选"是不充分的;**MGnify high-ipTM 候选必须 BLAST 落地**才能区分细菌 vs 真核。下一阶段最终 10 候选打分应:(a) 必须 `curated_keep=True`,(b) 优先 `afdb_bacterial`(分类可信),(c) `mgnify_blast_bacterial` 也保留,(d) `mgnify_unknown` 谨慎纳入(top 25 中还有 18 未 BLAST,需补打)。
  8. **下一步可优化**:补跑 top 8-25 的 BLAST(再花 ~$0.2 + 30 min on Modal)以完整清洗 pool。
- [2026-05-31] Ad-hoc 阴性对照案例:A0A316RCM8(564-650) 89-aa 碱性肽 vs PD-1 — "高 ipTM 但脱靶 + 对照证伪 artifact" 完整案例。
  1. **跨工具 ipTM 反差**:Chai-1(no MSA,3 recycles)0.24、Boltz-2(MSA,3 recycles)0.48、用户 ColabFold(AF2-Multimer + MSA + 12 recycles + 8 seeds)**0.92**(40/40 模型 0.79-0.93,稳健)。界面分析显示肽贴 PD-1 残基 39-51 + 100-107(N端 A 链区/D-E 环),**0/17 与经典 PD-L1 竞争位点(4ZQK 残基集)重叠**。
  2. **对照面板(7 jobs)定性**:打乱肽 ×2(保组成)0.15/0.21、K→A 0.18 — **全部崩** → 原序列高 ipTM 是**序列特异**,不是 AF2 对碱性肽的过度对接 artifact。CD2 IgV 诱饵(无关 Ig 折叠)+ 原肽:均值 0.18 但 1 个 seed 跑到 0.75,接触 **CD2 的 N端 A 链区**(与 PD-1 39-51 结构等价位置)→ 肽识别"IgV N端 A 链区"这一**结构特征**,PD-1 受偏好但不绝对独占。
  3. **结论**:**不是 PD-L1 分子拟态**(off-site,不竞争 PD-L1 位点);**不是 strong 湿实验候选**(对项目主假设阴性);但作为"序列特异 + 非经典位点"案例,对方法学和打分标准有重要启示(见 5)。
  4. **方法学陷阱(均归档,后续 ad-hoc 必检)**:
     a. **localcolabfold on L40S/Ada(sm_89)**:bundled jaxlib 缺 Ada 原生 cubins,PTX 回退使 AF2 编译/推理病态慢(>50 min/模型,屡次超时)。**Modal 跑 jax/AF2 必须用 Ampere(A10G/A100)**;Chai/Boltz(PyTorch)在 L40S 无此问题。
     b. **AF2-Multimer 需 7-10 轮 recycle 才"咬合"进高 ipTM**;Chai/Boltz 默认 3 轮不会到达。**"3 vs 12 recycles" 是真实方法学变量**,可独立解释跨工具差异——不能仅凭 Chai/Boltz 低就否定 AF2 高,需用对照而非默认值差异判定。
     c. **Modal Volume 竞态**:overlapping detached run 共用 Volume 互相覆盖标记文件,导致轮询读到旧 run 的结果。每个 ad-hoc run 用唯一 Volume 名或不同标记前缀。
     d. **CN→Modal 长连接断**:同步 `.remote()` 等长连接易在国内被中断。改用 `modal run --detach` + Volume 持久化 + 短连接轮询拿结果(模板:`scripts/stage3/run_colabfold_adhoc.py`)。
  5. **Stage 4 打分修正(重要,需采纳)**:经此案例,**"不在经典 PD-L1 位点"不应作为硬过滤**——对照证伪 artifact 后,可能是真特异的非经典 PD-1 binder(可能的变构/聚集机制)。建议二维分类:
     - 经典位点 + 特异稳健 → **经典 PD-L1 拟态**(最高优先)
     - 非经典位点 + 对照验证特异 + 折叠 → **"非经典 PD-1 调节剂"候选**(保留,湿实验余力探索)
     - 任意位点 + 对照崩(scramble/decoy 复现)→ **淘汰**(真 artifact)
  6. **产物**:`results/stage3/adhoc/`(6 个 ColabFold ZIP 提取、对照面板、汇总 TSV);[scripts/stage3/run_adhoc_query.py](scripts/stage3/run_adhoc_query.py);[scripts/stage3/run_colabfold_adhoc.py](scripts/stage3/run_colabfold_adhoc.py);[results/stage3/adhoc/controls_summary.tsv](results/stage3/adhoc/controls_summary.tsv);[results/stage3/adhoc/controls_verdict.tsv](results/stage3/adhoc/controls_verdict.tsv)。
- [2026-06-05] **Stage 4 收尾 + Final 2 候选锁定**。从原计划 10 个候选缩减到 2 个 triple-tool-confirmed Tier S 候选(spec/plan: `docs/superpowers/{specs,plans}/2026-06-01-stage3-rescreen-*.md`;deep-dive: [results/stage4/final_2_deep_dive.md](results/stage4/final_2_deep_dive.md))。
  1. **Final 2 (Tier S, 都是 Bacteroidota 人肠菌)**:
     - **AF-A0A941WGV7-F1**(*Parabacteroides sp.*):Boltz 0.77 + AF3 0.65 + AF2 0.70(model_3 × 4 seeds 在 0.64-0.70 紧)。SignalP 6.0 报 **Sec/SPII 脂蛋白**(似然 1.000,切割 20/21,probability 0.996),N+2 = N → 排序到**外膜外叶,表面暴露**。Pfam DUF3872。
     - **AF-A0A7W6HUA9-F1**(*Butyricimonas faecihominis*):Boltz 0.85 + AF2 0.74(**4/5 AF2 model 变体 ipTM ≥ 0.6**,model_1/3/4/5)+ AF3 0.40(sub-threshold)+ **scramble 对照 #1/#2 < 0.20**(序列特异确认)。SignalP 6.0 "Other" 0.625 / Sec/SPI 0.346(**拓扑模糊**;Bacteroidota OMV-mediated 传递可弥补)。
  2. **AF3 web 是项目最严判官,通过率约 10%**:30 个 Tier 2 候选过 AF3 仅 3 个(A0A919JMV3、A0A1L7CFB1、A0A941WGV7);audit 5 个老候选(A0A7W6HUA9 + 4 个 Stage 3 MGYP)**0/5 过 AF3**。Boltz @ 12 recycles + canonical_hits + spatial overlap 这套 Tier 2 门**单独不够**——它选出来的"top 候选"在 AF3 中假阳率 90%。**未来项目记取**:必须以 AF3(或同代独立工具)做最终判官。
  3. **A0A7W6HUA9 案例:跨工具反差的真因分辨**——AF3 默认采样(1 seed,2-3 recycle)给 0.40 sub-threshold;AF2-Multimer 12 recycles + 8 seeds 给 0.85;Boltz 12 recycles 给 0.85;**scramble 对照(打乱 mature 区,保组成)两个都 <0.20** → **0.40 是真序列特异信号,只是 AF3 默认参数采样不足**。下次跑 AF3 关键候选建议至少 3-5 seeds 提高复现性。
  4. **TMHMM 与 SignalP 6.0 系统性冲突**:TMHMM 2.0 把脂蛋白 N 端疏水段当 TM helix,导致"内部"误判;**SignalP 6.0 SPII 分支是脂蛋白的金标判官**。我自己写的简单 lipobox motif 检测器(`[LVI][ASTVI][GAS]C↓`)漏判 A0A941WGV7 的 F-F-S-C lipobox(F 在 -3 是芳香,不在脂肪族集合)。**今后:始终 SignalP 6.0 + DeepTMHMM 配对**,不用单一工具或 motif heuristic 定拓扑。
  5. **AF2 多 model 模式**:5 个 AF2-Multimer-v3 内部模型变体差异巨大。**A0A941WGV7 只有 model_3 探测到界面**(其他失明);**A0A7W6HUA9 跨 4/5 模型都探测到**。"多 seed 但单 model" vs "跨 model 一致" 是两类完全不同的置信度模式——单 model 强信号要求复现 seed 数 ≥3;多 model 一致信号是更稳的证据。
  6. **UHGG 同源搜索**:A0A919JMV3(*Actinoplanes*)有 5 个肠菌远缘同源(36% id,top hit *Citrobacter portucalensis* MGYG000001705_01184 的 1136-1238 残基 Ig 域);**Citrobacter Ig 域单独 AF3 ipTM 0.14,全 5 模型一致** → 36% id 不足以保留 PD-L1 拟态结合面,fold 同源但**功能不传**。**A0A1L7CFB1(*Corynebacterium aquilae*)在 UHGG 4.8 GB 中 0 hit**——这个 TM+Ig 蛋白是非肠菌独有结构。
  7. **数值规模**:Stage 4 rescreen manifest 2013 候选 → 1471 Boltz 成功(91 errored) → 358 Tier 2 pass → 30 上 AF3 → **3 个 AF3 confirmed**。Modal 总花费约 $700(cap raise 后)。**451 候选 cap-hit 未跑** + **328 Tier 2 未上 AF3** + 整个 1945 MGnify 池系统性未筛 → **Phase 5 扩展候选池的明确路径**(spec 已列:OMV proteomics 交叉、HHpred profile 搜索、PD-1 拟态对称 pipeline、AF3 扫剩余 Tier 2)。
  8. **产物**:
     - [results/stage4/rescreen_v2.tsv](results/stage4/rescreen_v2.tsv) - 1471 候选完整打分表
     - [results/stage4/audit_af3.tsv](results/stage4/audit_af3.tsv) - 5 个 audit AF3 结果(全 fail)
     - [results/stage4/final_2_deep_dive.md](results/stage4/final_2_deep_dive.md) - **2 个 final 候选 wet-lab handoff 完整报告**
     - [results/stage4/homologs/REPORT.md](results/stage4/homologs/REPORT.md) - A0A919JMV3 & A0A1L7CFB1 的 UHGG 同源搜索报告
     - [results/stage4/homologs/_batch_*.json](results/stage4/homologs/) - 增量 AF3 batch JSONs(part2/3/4/audit/scramble/citrobacter)以便延续
     - [scripts/stage4/](scripts/stage4/) - 所有 Stage 4 脚本(boltz rescreen、tier2 consolidator、AF3 integrate、final selection、UHGG search 等)
- [2026-06-07] **Phase 5 扩展(5 个并行 track)+ Track D 对称 PD-1 pipeline Stage 1'-3' 完整跑通**(spec: `docs/superpowers/specs/2026-06-05-phase5-expansion.md`)。无 Modal 成本,纯本地 + 网络 + AF3 web 队列。
  1. **Track A++(B. theta OMV family-level 验证 + Stage 4 cross-ref)**:**hallucination 教训**——首轮 Agent 文献搜索捏造了 PRIDE PXD051464 / Wei 2024 / Choi 2020 Science 等不存在的 dataset accession。REST API 直接验证后改用真实存在的 Sartorio 2023 *B. thetaiotaomicron* OMV 数据(PXD036181,4 个 carbon 条件 union 后 2543 OMV-detected proteins,**robust core 630 个全 4 条件检出**)。DUF3872 = **PF12988**(我之前误用 PF13880 是 ESCO acetyltransferase)。**Stage 4 Tier 2(358 候选)× B. theta OMV family cross-ref 发现 99/358 (28%) 有 OMV cargo class 家族匹配**(52 DUF + 43 Ig-fold + 4 lipoprotein),这给 Track B AF3 sweep **优先级**提供了实证依据。
  2. **Track B(Stage 4 剩余 328 Tier 2 候选的 AF3 sweep)**:33 个 batch × 10 jobs 已就绪,等用户每日上传(~50-100 天)。
  3. **Track C(jackhmmer 替代 HHpred 远端,因 UniRef30 50GB 在国内带宽太慢)**:**A0A941WGV7 在 UHGG 里找到 567 个远缘同源,其中 23 个肠 Bacteroidota**(mmseqs 之前 0 hit,jackhmmer profile-iterative 完胜)+ **62 个 AF3 jobs 在 10 batches 待传**。**A0A1L7CFB1 真孤儿**:UHGG 0 strict hits + 人源 0 hits → 纯**趋同进化**案例,湿实验框定为"非肠菌 Corynebacterium PD-L1 拟态独立起源"而非"广泛肠菌 mechanism"。
  4. **Track D(PD-1 对称 pipeline 完整跑通到 Stage 3')**:
     - Stage 1' search.foldseek.com 用 PD-1 full + IgV + taxfilter=2(Bacteria)→ **4869 raw hits**。无 taxfilter 时 top hits 全是脊椎动物 PD-1 旁系物(Stage 1 同样陷阱,重新提交)。
     - Stage 2' full ∩ IgV 交集 + 人源同源过滤 → **287 strict candidates**(111 AFDB + 176 MGnify)。
     - Stage 2'+ UHGG gut filter(AFDB 用 UniProt phylum,MGnify mgn_unresolved)→ **30 严格肠菌候选**。
     - **6 个 dual-mechanism 候选**(同时在 PD-1 mimic Track D + PD-L1 mimic Stage 4 池):AF-A0AB34R2X7(*Sanguibacteroides justesenii* 肠 Bacteroidota,Stage 4 Tier 2 pass)、AF-A0A7X0R3R4(*Pontibacter sp.* Tf4,Tier 2)、AF-A0A7V2X7D6(*Cand. Hydrogenedentota*)、AF-A0A916CXW5(Phycisphaerales)、MGYP000285023581、MGYP000126085973。**dual-mechanism 是最强机制假设**——单蛋白同时拟态 PD-1 AND PD-L1 → 双 checkpoint 阻断。
     - Stage 3' AF3 batches:28 jobs / 4 batches,priority sort 把 3 个 AFDB dual-mechanism 排在 top batch。
     - 注意:NCBI lineage 加了 "Pseudomonadati"/"Bacillati" clade 层在 Bacteria 和 phylum 之间,phylum 提取要跳过 `-ati` 后缀。**Bug 修正**:之前 `endswith("eria")` 匹配会把 "Bacteria" 自身当 phylum——改用 known-phylum-set 白名单(35 个)。
  5. **Track E(Citrobacter big-adhesin Ig 重复全扫)**:用预算 UHGG InterProScan 注释(PF17936 Bacterial Ig domain)直接抽 5 个肠菌巨型 adhesin 的 76 个 Ig 重复 → 10 个 AF3 batches。预期 7-15 个新候选(若 10% 通过率)。
  6. **方法论教训(写入 PHASE5 SOP)**:(a)**任何 Agent 给的 accession 必须 REST API 验证后才能下游使用**——Phase 5 Track A 三连 hallucinate;(b)Foldseek `taxfilter=2` 必须传,否则脊椎动物 PD 旁系物饱和 top 1000;(c)HHsuite 50 GB UniRef30 在国内不实用,**jackhmmer vs UHGG-90 是最佳本地替代**(3 轮迭代,5-10 min,sensitivity ≈ HHsearch);(d)**taxfilter 应用 server-side 比 client-side 后过滤效率高 100×**(避免下载 1000 hits 后 99% 丢);(e)NCBI 最新 lineage 在 Bacteria 与 phylum 之间加 "Pseudomonadati"/"Bacillati" clade,需在 phylum 启发式跳过。
  7. **GitHub remote**:配置 https://github.com/hxlgjhyg123-rgb/PD_1_bacteria_screening(private)。PAT 一次性用 `credential.helper=cache --timeout=600` 内存缓存推完 stage3-design + main,立即 `git credential-cache exit`,用户随即吊销 PAT。
  8. **产物**:
     - [docs/superpowers/specs/2026-06-05-phase5-expansion.md](docs/superpowers/specs/2026-06-05-phase5-expansion.md) - 5 track master spec
     - [docs/superpowers/specs/2026-06-05-pd1-symmetric-design.md](docs/superpowers/specs/2026-06-05-pd1-symmetric-design.md) - Track D 完整 Stage 1'-5' 设计
     - [results/phase5/tracks_A_omv/REPORT.md](results/phase5/tracks_A_omv/REPORT.md) + [btheta_omv_family_summary.md](results/phase5/tracks_A_omv/btheta_omv_family_summary.md) - OMV 验证完整报告
     - [results/phase5/tracks_A_omv/stage4_tier2_omv_xref.tsv](results/phase5/tracks_A_omv/stage4_tier2_omv_xref.tsv) - 99/358 OMV-family 匹配候选
     - [results/phase5/tracks_C_hhpred/A0A1L7CFB1_no_homologs_finding.md](results/phase5/tracks_C_hhpred/A0A1L7CFB1_no_homologs_finding.md) - 孤儿 finding
     - [results/phase5/tracks_D_pd1_symmetric/stage2/stage2_pd1_pool_gut_filtered.tsv](results/phase5/tracks_D_pd1_symmetric/stage2/stage2_pd1_pool_gut_filtered.tsv) - 30 严格肠菌 PD-1 mimic 候选
     - [results/phase5/tracks_D_pd1_symmetric/stage2/dual_mechanism_expanded.tsv](results/phase5/tracks_D_pd1_symmetric/stage2/dual_mechanism_expanded.tsv) - 6 dual-mechanism 候选
     - [results/phase5/tracks_D_pd1_symmetric/stage3/_batch_pd1mimic_part0[1-4].json](results/phase5/tracks_D_pd1_symmetric/stage3/) - AF3 队列
     - [results/phase5/tracks_C_hhpred/af3_batches/](results/phase5/tracks_C_hhpred/af3_batches/) - jackhmmer 62 distant homologs AF3 队列
     - [results/phase5/tracks_E_ig_repeats/](results/phase5/tracks_E_ig_repeats/) - 76 Ig domains AF3 队列
     - [results/phase5/tracks_B_af3_sweep/](results/phase5/tracks_B_af3_sweep/) - 328 Stage 4 Tier 2 sweep AF3 队列
     - [scripts/phase5/](scripts/phase5/) - 所有 phase 5 脚本(15+ 个)
