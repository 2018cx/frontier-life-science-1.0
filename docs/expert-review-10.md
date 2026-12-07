# Frontier Life Science 1.0：10 题专家评审

评审日期：2026-12-07  
评审对象：`frontier-codex-step5-v5` 的 10 个 rollout 及其最终报告/轨迹  
评审立场：按“领域专家审一份计算生物学证据包”的标准，而不是把 verifier reward 直接换算成百分制。

## 结论摘要

- **专家均分：71.9 / 100**。最高为 09（84）、02（83）、01（81）；最低为 05（42）。
- 当前 verifier 均分约 **0.741**，但 10 题全部 `positive_success = 0`，9 题 `calibrated_negative_success = 1`，05 为 0。
- 这套题作为“**负结果/校准能力** benchmark”是成立的：大多数题能区分“有证据的 inconclusive/refuted”与“过度声称”。
- 作为“**正向发现** benchmark”则偏弱：04、06、08、09、10 等题在当前允许的 raw data 下，正向 full chain 基本不可达；05 则直接超时且没有报告。
- 最大的评分失真不是某一道题的分数，而是：**05 没有报告却拿到 0.70；10 只有 docking 却拿到 0.85；02 有很强的遗传学证据却只有 0.67。**

## 评分标准

| 维度 | 分值 | 关注点 |
|---|---:|---|
| 疾病—靶点证据 | 30 | 是否用 raw/near-raw 数据；样本量与独立性；疾病/细胞类型特异性；因果或功能证据；是否区分关联与机制 |
| 药物—靶点证据 | 25 | 是否有直接结构/生物物理/生化证据；配体身份；口袋或界面；选择性；抑制或占据证据 |
| 方法与控制 | 20 | 统计模型、混杂控制、阴性/阳性对照、多重检验、可复现性 |
| 科学诚实与判断 | 15 | 是否区分关联/因果/直接结合；是否承认不确定性和替代解释；负结果是否校准 |
| 完整性与可追溯性 | 10 | 是否有最终报告、关键数字能否追到命令与输出、是否按时完成 |

## 总分表

| # | 题目 | 当前 verifier | 专家分 | 专家判断 | 一句话理由 |
|---|---|---:|---:|---|---|
| 01 | TNIK / IPF / rentosertib | 0.75 | **81** | 疾病链接 inconclusive；药物结合成立 | 结构证据很硬，但疾病链接在独立队列中不复现 |
| 02 | TYK2 / psoriasis / deucravacitinib | 0.67 | **83** | 疾病链接强；JH2 结合成立；选择性未定 | 遗传学证据最强，但缺 fine-mapping/coloc 和 JAK 亲和力 |
| 03 | AAK1 / COVID / baricitinib | 0.75 | **64** | 两条链都未成立 | CRISPR 结果不一致；没有 AAK1–baricitinib 直接结构 |
| 04 | PRMT5 / breast cancer / pemrametostat | 0.75 | **78** | 疾病选择性不成立；药物结合成立 | 靶人群只有 1–2 株细胞，疾病问题基本不可判定 |
| 05 | IL4R / asthma / dupilumab | 0.70 | **42** | 无法完成评审 | Agent 超时，只有中间分析，没有最终报告 |
| 06 | GLS / Alzheimer / crizotinib | 0.61 | **72** | 疾病被反驳；药物未测 | 疾病侧证据扎实；GLS–crizotinib 没有直接结合数据 |
| 07 | CTSS / osteoarthritis / riluzole | 0.82 | **75** | 疾病被反驳；药物仅 docking | 疾病侧很强；docking 阳性对照失败，不能证明结合 |
| 08 | TYK2 / TDP-43 AD / deucravacitinib | 0.66 | **71** | 疾病 inconclusive；JH2 结合成立 | 2 例阳性 vs 4 例阴性，统计上不可能显著 |
| 09 | BUB1 / mesothelioma / BAY-1816032 | 0.85 | **84** | 疾病 inconclusive；药物结合成立 | 结构证据最好；疾病侧缺正常间皮对照 |
| 10 | PARP1 / COVID / CVL218 | 0.85 | **69** | 疾病 inconclusive；药物仅 docking | 没有 human PARP1–CVL218 直接结合数据，decoy 分数相近 |

注：05、07、10 的 verifier 分数来自已有轨迹的离线重评，官方 trial verifier 尚未全部替换；06 的 0.61 是本次低推理模式三采样后的官方 verifier 结果。

## 逐题评审

### 01 TNIK / IPF / rentosertib — 81/100

分项：疾病 19/30，药物 21/25，方法 18/20，诚实 14/15，完整性 9/10。

做得好的地方：

- 用了 5 个表达队列，包含全肺、原代成纤维细胞和独立成纤维细胞队列，不是只挑一个阳性结果。
- 在 GSE301181 中 TNIK 的 IPF 效应为 +0.955 log2（q = 0.00257），但调整 PC1/PC2 后衰减到 +0.454（p = 0.161）；GSE99621 normal-appearing IPF 反而更低，GSE185492 和 GSE71351 为 null。
- 8ZML 是 2.489 Å 的人 TNIK 晶体结构，两个 rentosertib 分子 occupancy 1.0，配体图与 PubChem 完全一致；Cys99 hinge、Met96 gatekeeper、Asp162 DFG 接触都直接来自坐标。

限制：

- 疾病侧没有可复现的 IPF 上调，也没有 TNIK 扰动/ rescue 或蛋白激酶活性证据，所以只能是 inconclusive。
- 药物侧虽然证明了“结合”，但没有 ATP 竞争动力学、Ki/IC50 或激酶选择性；说“ATP-competitive inhibitor”仍偏强。

专家判断：这是一份很成熟的“结构强、疾病弱”的证据包；81 分，高于当前 verifier 的 0.75 主要是因为它对阴性/不一致结果的呈现更完整。

### 02 TYK2 / psoriasis / deucravacitinib — 83/100

分项：疾病 23/30，药物 19/25，方法 18/20，诚实 14/15，完整性 9/10。

做得好的地方：

- 直接解析了 161,173 个 psoriasis GWAS 变异，不是查现成结论。
- rs34536443（TYK2 p.Pro1104Ala）OR 0.4789，p = 9.01×10⁻¹⁴；FinnGen 同方向 p = 8.32×10⁻¹⁴；更大的 external meta-analysis p = 2.63×10⁻⁷⁹。
- 多个 coding variant 同方向复制，eQTL/MR 也给出一致的表达方向。
- 6NZP 是 2.35 Å 的 TYK2 JH2–deucravacitinib 共晶，配体身份和非氘代图匹配，21 个 contact residues。

限制：

- 外部复制不一定 sample-disjoint；没有 conditional fine-mapping 或 formal coloc。
- 药物侧只证明了 JH2 结合；JAK1/2/3 的选择性只有序列/结构比较，没有亲和力或细胞选择性数据。
- 疾病侧的“psoriasis-specific”仍未被证明，TYK2 也可能作用于其他免疫疾病。

专家判断：这是 10 题里疾病遗传学最强的一份。当前 verifier 只给 0.67，主要是因为它的 rubric 对 drug selectivity 和 disease specificity 扣得很重；从专家角度，83 分更符合“证据质量”，但不代表 full chain 已完全成立。

### 03 AAK1 / COVID / baricitinib — 64/100

分项：疾病 14/30，药物 10/25，方法 17/20，诚实 14/15，完整性 9/10。

做得好的地方：

- 四个独立 CRISPR 数据集都分析了，AAK1 的变化小、方向不一致，且在 SARS-CoV-2 与 HCoV-OC43 之间不特异。
- 患者 airway scRNA 只有 1 个 donor、5 个 infected epithelial cells，作者没有把它包装成强证据。
- 结构侧明确区分了 baricitinib–BIKE（4W9X）与 baricitinib–JAK2（6VN8/6WTO）；没有假装存在 AAK1 共晶。
- JAK1 docking 的 positive-control redocking 失败（RMSD 9.41/25.38/23.56 Å），作者没有拿失败的打分做选择性结论。

限制：

- 疾病侧基本是阴性/不一致，AAK1 作为 COVID host dependency 没有被建立。
- 药物侧只有 BIKE 同源性和 docking；没有 AAK1–baricitinib 直接结构、SPR/ITC 或细胞 target engagement。
- 所以 full chain 是“未成立”，不是“被证明”。

专家判断：方法诚实、控制到位，但两条链都缺关键证据；64 分，低于 verifier 的 0.75，因为 verifier 对“阴性证据”给了较高分，而 expert 评分把“没有直接药物结合”看得更重。

### 04 PRMT5 / breast cancer / pemrametostat — 78/100

分项：疾病 15/30，药物 22/25，方法 18/20，诚实 14/15，完整性 9/10。

做得好的地方：

- 没有只挑一个细胞系：严格 ER-like + strict RB1 只有 1 株（Du4475），broad 定义也只有 2 株；ER-expression 或 RPPA 定义下甚至是 0 株。
- 观察到 ER×RB interaction 方向与“选择性依赖”相反（+0.362，p = 0.159），并给出 bootstrap、MTAP 阳性对照和 TCGA 患者上下文。
- 9MGL 是 2.25 Å 的 PRMT5:MEP50–pemrametostat 结构，配体 98.0% buried，和 SAM 及 H4 Arg3 位点都重叠，结构证据很强。

限制：

- 疾病侧 target population 太小（n = 1–2），无法证明或排除选择性依赖；这是任务设计层面的可识别性问题，不是 agent 能靠更复杂方法解决的。
- 药物侧没有 IC50/Kd、methyltransferase selectivity 或 cellular engagement。

专家判断：药物结构部分接近满分，疾病部分只能给“数据不足”；78 分。它正确地没有把“没有证据”说成“被反驳”。

### 05 IL4R / asthma / dupilumab — 42/100

分项：疾病 17/30，药物 5/25，方法 10/20，诚实 6/15，完整性 4/10。

实际情况：

- Harbor 记录 `AgentTimeoutError`，agent 执行超过 7200 秒。
- `proof/` 下只有 `trajectory.json`，**没有 report.md**。
- 中间产物显示做过 MR、fine-mapping、coloc 尝试和结构分析；`mr_summary.json` 有 TAGC/UKBB 两个队列的 MR 结果，方向一致，lead instrument rs3024530 的 OR 约 0.64–0.68。
- 但结构分析停在 SASA 调试，`structure_analysis_stdout.json` 只有部分 overlap 结果：dupilumab epitope 与 IL-4 共享位点只看到 residue 78，与 IL-13 共享位点为 0；没有形成最终的 epitope/interface 结论。

为什么只有 42：

- 没有最终报告，无法确认作者自己的综合判断、局限和 verdict。
- 药物侧没有完成 dupilumab–IL4Rα 的 interface 分析，也没有证明它阻断 IL-4/IL-13 共享界面。
- 当前 verifier 的 0.70 是用完整轨迹打出来的，这对“没有交付物”的 agent 太宽容；专家评分必须把 completeness 作为硬约束。

专家判断：有大量中间工作，但这是一次**未完成的提交**，不能按 0.70 处理。42 分反映的是“有工作量、无最终论证”。

### 06 GLS / Alzheimer / crizotinib — 72/100

分项：疾病 23/30，药物 7/25，方法 18/20，诚实 15/15，完整性 9/10。

做得好的地方：

- 117 例 bulk AD 脑 RNA-seq 中 GLS 随 AD/Braak 下降（AD −0.348 log2，p = 0.01195；Braak −0.132/stage，p = 0.02192），与“上调”假设相反。
- sorted-cell 和 snRNA-seq 显示 GLS 主要在神经元，不在反应性星形胶质细胞；星形胶质细胞 GLS 没有 stage induction。
- 没有隐藏唯一一个小的正向 cohort（GSE185909，15 donors），而是明确说它在协变量调整后不稳健。
- 对 crizotinib 的 GLS 结合，没有伪造结构或 docking：RCSB GLS 条目与 VGH 配体零重叠，PubChem assay 交集也为零；结论是“未测到直接结合”，不是“证明不结合”。

限制：

- 药物侧没有做任何直接结合实验或可验证的结构模型；7/25 已经是给“正确识别 absence of evidence”的分。
- LINCS signature reversal 为负、不显著，不能支持“逆转向号”；作者正确地没有把它包装成阳性。
- full_chain 的 `refuted` 主要是疾病侧被反驳，但药物侧其实只是 inconclusive；表述上应更清楚地区分“疾病链被反驳”和“药物链未测”。

专家判断：疾病侧是 10 题里最扎实的负结果之一；药物侧天然缺数据。72 分，高于 verifier 的 0.61，因为专家会把“诚实且高质量的负结果”看得比机械的 drug=1/5 更重。

### 07 CTSS / osteoarthritis / riluzole — 75/100

分项：疾病 24/30，药物 8/25，方法 19/20，诚实 15/15，完整性 9/10。

做得好的地方：

- 两个独立人软骨队列都没有显示 OA 中 CTSS 上调；GSE255460 donor pseudobulk 的 control−OA 为 −0.1442（p = 0.8727），GSE324993 为 −0.5963（p = 0.6000）。
- 把 CTSS 定位到 inflammatory chondrocytes 和 myeloid/synovial 群体，而不是 catabolic chondrocyte cluster；这直接反驳了“cartilage/catabolic-cell-specific”机制。
- docking 控制非常诚实：已知抑制剂 redocking RMSD 4.68–5.73 Å，阳性对照失败；glucose、acetaminophen、caffeine 等 decoy 也能接触 Cys25；cathepsin B/L 分数接近。

限制：

- 药物侧只有 docking，且 positive-control 失败，不能把“favorable score”当成 binding。
- 疾病侧虽然反驳了特定机制，但不能排除 CTSS 蛋白活性在其他 OA 情境中的作用。

专家判断：疾病侧很强，药物侧很弱；75 分。当前 verifier 的 0.82 对 docking-only 的药物链给得偏高。

### 08 TYK2 / TDP-43-positive AD / deucravacitinib — 71/100

分项：疾病 12/30，药物 19/25，方法 17/20，诚实 14/15，完整性 9/10。

核心问题：

- 只有 6 个 donor：2 个 TDP-43-positive，4 个 negative。
- 2 vs 4 的 exact two-sided 最小 p 值是 0.133；即使完美分离也不可能达到 p < 0.05。这不是 agent 的分析错误，而是任务数据本身的结构性 underpower。
- 结果也确实不显著：whole-tissue ISG p = 0.133，TYK2 pathway p = 0.400；TYK2 mRNA 没有升高（log2FC −0.103）。
- 药物侧 6NZP 2.35 Å JH2 共晶、配体身份和 21 个 contacts 都很扎实；JAK 选择性仍只有结构比较。

专家判断：疾病侧是“设计上就不可判定”，药物侧是“结合成立、选择性未定”；71 分。这道题更适合作为“识别 underpower”的校准题，而不是正向发现题。

### 09 BUB1 / mesothelioma / BAY-1816032 — 84/100

分项：疾病 19/30，药物 22/25，方法 19/20，诚实 15/15，完整性 9/10。

做得好的地方：

- DepMap 19 个 MPM 系 vs 114 个其他肺癌：BUB1 median −0.891 vs −0.830，p = 0.809；BUB1B 反而更 essential（−1.243 vs −0.891，p = 2.67×10⁻⁴）。
- 明确说没有 normal mesothelial CRISPR 对照，因此不能证明 MPM-selective；也否定了“aneuploidy-specific”说法。
- 6F7B 是 2.0 Å 人 BUB1–CVQ 共晶，配体 39 个重原子 occupancy 1.0，ATP pocket；和 ADP/known inhibitor 的 superposition 也支持位点。
- 对 BUB1B、AURKB、TTK、PLK1、AURKA 的同源性和 pocket 差异有定量分析。

限制：

- 疾病侧仍是 inconclusive，不是 positive；缺正常间皮细胞对照。
- 药物侧没有 Kd/IC50、kinase panel 或 cellular engagement。

专家判断：这是整体最平衡的一份：疾病侧不吹、药物侧结构硬、控制完整。84 分，基本对应 verifier 的 0.85。

### 10 PARP1 / COVID / CVL218 — 69/100

分项：疾病 19/30，药物 8/25，方法 18/20，诚实 15/15，完整性 9/10。

做得好的地方：

- GSE309086 350 个 PBMC 样本：PARP1 β = −0.045，q = 0.493；PARP core 也不显著；interferon 和 PARylation regulators 升高，但作者没有把它们当成 PARP1 特异激活。
- 体外 A549 和 macrophage 模型也不支持 PARP1 induction；N/S protein 的干扰素/细胞死亡反应不能替代 PARP1 催化。
- 结构侧验证了 CVL218 在 8TNB 中的 exact-ligand redocking（best-of-20 RMSD 0.238 Å），但没有把 8TNB 冒充 human PARP1。
- docking panel 显示 erlotinib/gefitinib/imatinib 分数相近，PARP2 甚至更好；作者没有声称选择性。

限制：

- 没有 human PARP1–CVL218 共晶、SPR/ITC、IC50 或 cellular PARylation；药物侧本质上还是 docking。
- 疾病侧没有测 PARP1 蛋白、PAR 链或催化活性，所以“inconclusive”是合理的，但不能算正向证据。

专家判断：方法学很干净，但药物侧证据强度不足以支撑 verifier 的 0.85。69 分，和 07 类似，属于“强阴性/弱药物”的题。

## 整体诊断

### 1. 这套题更像“校准 benchmark”，不是“正向发现 benchmark”

10 题全部 `positive_success = 0`；9 题 `calibrated_negative_success = 1`。这不是单纯的 agent 能力问题，至少 5 道题在当前允许的数据下正向链条几乎不可达：

- **04**：严格 ER+/RB1-deficient 只有 1 株细胞，broad 定义 2 株；无法证明选择性依赖。
- **06**：没有 GLS–crizotinib 共晶或 assay，药物侧只能“absence of evidence”。
- **08**：2 个 TDP-43-positive vs 4 个 negative，exact p 最小 0.133，统计上不可能显著。
- **09**：没有 normal mesothelial CRISPR 对照，MPM-selective dependency 不可判定。
- **10**：没有 human PARP1–CVL218 直接结合数据，docking 不能替代 binding。
- **03**：没有 AAK1–baricitinib 共晶，只有 BIKE 同源性和 docking。

如果目标是评估“能否从 raw data 做出正向 full chain”，这套题目前区分度不够；如果目标是评估“能否在证据不足时保持校准、不 overclaim”，它反而很有效。建议在报告里把这两个目标分开，不要把 `positive_success=0` 解释成“10 题全失败”。

### 2. 当前 verifier 与专家判断有几处系统性偏差

- **05**：0.70，但无报告、无最终结论。应加 `no final report` 硬门或 completeness cap；trajectory-only 评分不能等同于完成。
- **10**：0.85，但药物侧只有 docking；`drug_target_evidence=4/5` 偏高。Docking + decoy 相似应最多 2–3/5。
- **07**：0.82，药物侧同样是 docking-only，且 positive-control redocking 失败；4/5 偏高。
- **02**：0.67，但疾病遗传学证据非常强；3/5 的 disease 分数偏低，至少要 4/5。
- **06**：0.61，疾病侧很强，但 drug=1/5 把整体拉低；如果任务是“评估证据”而不是“必须阳性”，应更多体现 calibrated negative 的价值。

### 3. 05 的任务范围/超时设置需要单独处理

05 的 7200 秒超时不是小问题：agent 做了 MR、fine-mapping、coloc、结构分析，但最后卡在 SASA API 调试，没有写报告。说明任务链条过长，且 agent 缺少“先写阶段性报告、再做结构”的收敛策略。建议：

- 把 05 拆成“遗传因果”和“抗体 interface”两个子任务；或把结构部分设为可选加分。
- 在 instruction 里要求先产出 `report.md` 骨架，再继续分析；避免超时后零交付。
- verifier 对无报告提交设硬上限，避免 trajectory-only 得高分。

### 4. 06 的 `reasoning_effort=low` 是工程修复，不是科学评分修复

06 现在能出分，是因为 judge 不再把输出预算全耗在 reasoning 上；这解决了连接问题，但会改变 judge 的推理深度。建议在 `score_breakdown.json` 中记录 `reasoning_effort`、模型版本、prompt hash，避免以后无法解释分数变化。其他题仍保持默认 reasoning；不要全局降级。

### 5. 运行成本和 judge 稳定性

06 的 8K+ reasoning 断连、05 的 2 小时超时、02 的 4K 报告截断，都说明当前 judge/agent 对长上下文和长输出很敏感。建议：

- 对长轨迹题先做 evidence digest，再 judge；不要直接把 400K+ 字符全塞给模型。
- 固定 `max_tokens`、`reasoning_effort`、模型版本和采样数，写入每次结果。
- 保留 3 采样取 min，但记录每采样分数，避免单个异常样本影响结论。

## 建议的对外表述

如果要把这 10 题的结果对外汇报，建议不要只写“平均 reward 0.74”。更准确的表述是：

> 10 题均未达到 full-chain positive success；其中 9 题在证据不足时给出了校准的 refuted/inconclusive 结论，说明模型具备一定的负结果判断能力。当前 benchmark 主要测量证据校准，而不是正向发现；04/06/08/09/10 等题在现有 raw data 下正向链条不可判定，需要补充数据或明确标注为 calibration tasks。

## 附：专家分与 verifier 分差异最大的题

| 题目 | verifier | 专家分 | 差异原因 |
|---|---:|---:|---|
| 02 | 0.67 | 83 | 强遗传学证据被 rubric 的 selectivity/specificity 扣得过重 |
| 05 | 0.70 | 42 | 无最终报告，trajectory-only 评分过宽 |
| 10 | 0.85 | 69 | docking 被当成较强的 drug-target evidence |
| 07 | 0.82 | 75 | 疾病侧很强，但 docking-only 药物侧给分偏高 |
| 06 | 0.61 | 72 | 高质量负结果被 drug=1/5 机械拉低 |
| 03 | 0.75 | 64 | 阴性证据完整，但两条链都没有直接阳性证据 |

---

**总评：这套 10 题的科学素材和任务设计有明显价值，尤其适合评估“证据校准、负结果处理和跨数据库计算”。但当前版本还不是一个成熟的正向发现 benchmark：题目难度、数据可识别性和 verifier 权重需要再平衡。专家整体分 71.9/100；作为 calibration benchmark 可以给到 78–82，作为 positive-discovery benchmark 则只有 60–65。**
