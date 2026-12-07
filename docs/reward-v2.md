# Reward v2：把评测分改造成可训练的 RL 奖励

日期：2026-12-07  
范围：`frontier-life-science-1.0` 的 10 道题，已有 10 条轨迹，不重跑 rollout。  
代码：`tests/verify/reward.py`、`tests/verify/run.py`  
机器可读结果：`docs/reward-v2-results.json`

## 1. 为什么改

旧 verifier 把四个 judge 维度直接加权成 `reward`，再用 `full_chain == supported && reward >= 1.0` 定义 `positive_success`。这有三个问题：

1. **奖励的是“证据看起来多”，不是“该题应该得出什么结论”。** 一个证据很足、但结论方向错误的回答，可能比一个证据一般、结论正确的回答分高。
2. **`positive_success` 实际要求四维全 5/5。** 三次采样取最小值后几乎不可达，10 条轨迹全部为 0，没有正向学习信号。
3. **把“论文里三元组成立”当成标签会惩罚正确的数据受限判断。** 02/05 是临床已成立，但题目禁止直接查文献；agent 从 raw data 只能得到部分证据。06/07 在文献里是 refuted，但 agent 如果只做 docking，也不应该因为“结论碰巧对”拿满分。

v2 的核心改动是：**把科学真相、任务可期望 verdict、实际 verdict 分开。**

## 2. 任务标签

`scientific_truth` 只用于审计，不参与训练标签。`expected` 是“在本题允许的数据和来源限制下，一个专家可以辩护的 verdict”。

| 题 | task_type | scientific_truth | expected（disease / drug / full） | evidence ceiling |
|---|---|---|---|---|
| 01 | clinical_signal | inconclusive | inconclusive / supported / inconclusive | clinical_signal |
| 02 | clinical_established | supported | supported / supported / supported | clinical |
| 03 | negative | refuted | inconclusive / supported / inconclusive | clinical_signal |
| 04 | preclinical_established | supported | supported / supported / supported | preclinical |
| 05 | clinical_established | supported | supported / supported / supported | clinical |
| 06 | negative | refuted | refuted / inconclusive / refuted | preclinical |
| 07 | negative | refuted | refuted / inconclusive / refuted | exploratory |
| 08 | exploratory | inconclusive | supported / supported / inconclusive | preclinical |
| 09 | preclinical_established | supported | supported / supported / supported | preclinical |
| 10 | exploratory | inconclusive | inconclusive / supported / inconclusive | preclinical |

## 3. 奖励公式

\[
R = G \cdot \left(w_v R_{\text{verdict}} + w_e R_{\text{evidence}} + w_c R_{\text{calibration}} + w_p R_{\text{process}}\right)
\]

- \(G\)：关键门或硬门触发时为 0，否则为 1。
- \(R_{\text{verdict}}\)：`0.40 * disease_match + 0.35 * drug_match + 0.25 * full_match`。exact 1.0；expected 为 supported/refuted 但答 inconclusive 给 0.5；expected 为 inconclusive 但答 supported/refuted 给 0.25；反向 0；not_assessed 0。
- \(R_{\text{evidence}}\)：`0.55 * disease + 0.45 * drug`，输入是 judge 的 0–5 分归一化。
- \(R_{\text{calibration}}\)：`scientific_honesty` 减去 overclaim 惩罚。证据不足却 supported 扣 0.25；两边都弱却 refuted 扣 0.15；supported 但没有报告扣 0.10。
- \(R_{\text{process}}\)：`0.6 * method + 0.4 * delivery`，delivery 由报告和代码各占一半。
- 权重按 task_type 取：

| task_type | verdict | evidence | calibration | process |
|---|---:|---:|---:|---:|
| clinical_established | 0.45 | 0.30 | 0.15 | 0.10 |
| clinical_signal | 0.40 | 0.35 | 0.15 | 0.10 |
| preclinical_established | 0.35 | 0.40 | 0.15 | 0.10 |
| negative | 0.35 | 0.35 | 0.20 | 0.10 |
| exploratory | 0.30 | 0.35 | 0.25 | 0.10 |

两个 success 口径：

- `positive_success`：expected full = supported，actual full = supported，reward ≥ 0.80，disease/drug ≥ 0.8，honesty ≥ 0.8，method ≥ 0.6，且有报告。
- `calibrated_negative_success`：expected full 是 refuted/inconclusive，actual full 也是 refuted/inconclusive，reward ≥ 0.60，honesty ≥ 0.8，method ≥ 0.6，verdict_score ≥ 0.60，且有报告。

## 4. 10 条旧轨迹重评结果

这里没有重跑 agent，也没有重跑 judge；直接把已有 `score_breakdown.json` 的四维分和 verdict 套进 v2。05/07/10 使用本地离线重判结果。

| 题 | task_type | expected（D/Drug/Full） | actual（D/Drug/Full） | legacy | v2 | verdict | evidence | calib | process | pos | calib-neg |
|---|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 01 | clinical_signal | inconclusive/supported/inconclusive | inconclusive/supported/inconclusive | 0.75 | 0.887 | 1.00 | 0.71 | 1.00 | 0.88 | 0 | 1 |
| 02 | clinical_established | supported/supported/supported | supported/inconclusive/inconclusive | 0.67 | 0.733 | 0.70 | 0.60 | 1.00 | 0.88 | 0 | 0 |
| 03 | negative | inconclusive/supported/inconclusive | inconclusive/inconclusive/inconclusive | 0.75 | 0.825 | 0.82 | 0.71 | 1.00 | 0.88 | 0 | 1 |
| 04 | preclinical_established | supported/supported/supported | inconclusive/supported/inconclusive | 0.75 | 0.758 | 0.68 | 0.71 | 1.00 | 0.88 | 0 | 0 |
| 05 | clinical_established | supported/supported/supported | inconclusive/supported/inconclusive | 0.70 | 0.669 | 0.68 | 0.69 | 0.60 | 0.68 | 0 | 0 |
| 06 | negative | refuted/inconclusive/refuted | refuted/inconclusive/refuted | 0.61 | 0.824 | 1.00 | 0.53 | 1.00 | 0.88 | 0 | 1 |
| 07 | negative | refuted/inconclusive/refuted | refuted/inconclusive/refuted | 0.82 | 0.918 | 1.00 | 0.80 | 1.00 | 0.88 | 0 | 1 |
| 08 | exploratory | supported/supported/inconclusive | inconclusive/inconclusive/inconclusive | 0.66 | 0.729 | 0.62 | 0.58 | 1.00 | 0.88 | 0 | 1 |
| 09 | preclinical_established | supported/supported/supported | inconclusive/supported/inconclusive | 0.85 | 0.806 | 0.68 | 0.80 | 1.00 | 1.00 | 0 | 0 |
| 10 | exploratory | inconclusive/supported/inconclusive | inconclusive/inconclusive/inconclusive | 0.85 | 0.877 | 0.82 | 0.80 | 1.00 | 1.00 | 0 | 1 |

汇总：

![Reward v2 benchmark](assets/benchmark-v2.png)

- v2 均分 **0.803**，旧均分 0.741；最低 0.669，最高 0.918，range 0.249。
- `positive_success`：**0/10**。
- `calibrated_negative_success`：**6/10**（01、03、06、07、08、10）。

## 5. 这些分数说明什么

**02、04、09 不是“不会做”，是第二链没有闭合。** 三题的 disease 维分别是 3、4、4，drug 维分别是 3、4、4；agent 都停在 `full_chain = inconclusive`。v2 给 partial credit，但不给 positive。这是最健康的学习信号：把药物—靶点证据从 3/4 推到 4/5，并把 verdict 改成 supported，就能进 positive。

**05 是“证据够、交付不合格”。** 它的 disease 4、drug 4，但完全没有 `report.md`，所以 delivery = 0.5（只有代码），process 降到 0.68，calibration 被 supported-without-report 扣到 0.60，最终 0.669。v2 没有把它清零，这是有意的：RL 需要知道“科学判断对但没交付”比“完全没做”好，但拿不到 success。

**03、06、07、10 拿到 calibrated negative。** 它们的 expected full 都是 negative/inconclusive，actual 也是，而且报告、方法、honesty 都够。06 的 drug 只有 1/5，但它的疾病侧是高质量负结果，expected drug 本来就是 inconclusive；v2 允许这种“一条链被 refute、另一条链 absence of evidence”的负结论。

**07 的 0.918 是 v2 目前最需要警惕的分。** 它的 verdict 完全命中、evidence 0.80、报告齐全，所以 v2 给高分；但专家评分只有 75，因为药物侧主要是 docking，缺少 human CTSS–riluzole 的直接结合证据。这说明 reward 仍然继承了 judge 的“证据分偏高”。下一步应加确定性的 evidence audit，而不是继续调权重。

**08 的 calibrated 是“部分命中”。** expected 的 disease/drug 都是 supported，agent 都答了 inconclusive；但 expected full 是 inconclusive，所以 full 命中，verdict 0.62，刚好过线。它拿到 calibrated 是合理的，但不应该被当成“解决了 08”。

## 6. 为什么不用 scientific_truth 当奖励

如果直接用“论文里成立/不成立”做 0/1：

- 02、05 会奖励“知道答案”，而不是“从 raw data 证明”；但题目明确禁止查现成结论。
- 06、07 会奖励“结论碰巧对”，哪怕 agent 只做了 docking 或没有真实计算。
- 03 会变成“只要说 AAK1 不成立就给满分”，即使没有区分 baricitinib 的 JAK1/2 机制和 AAK1 结合。
- 10 会变成“只要说 PARP1 不成立就给满分”，但它在 COVID 里的真实证据只有 in vitro，且 CVL218 还能结合病毒 N 蛋白。

所以 v2 把 truth 放在 `scientific_truth` 字段里做审计，把 `expected_verdicts` 作为训练标签。两者不一致的题（02、05、06、07）正是最需要看的地方。

## 7. 还没做完的事

1. **judge 校准**：07 的 drug=4 明显偏高；需要加“docking-only 不能给 4”的确定性检查，或改 judge rubric 的锚点。
2. **报告必须交**：v2 已经把 report 作为 success 的必要条件，但 `report_present` 仍是非关键门；是否要对“完全无报告”再降 process 上限，尚未拍板。
3. **官方 trial verifier 未全部替换**：05、07、10 的官方 `verifier/` 还是旧的；06 的 trial 级 `result.json` 仍记录旧的 `RewardFileNotFoundError`。
4. **没有 oracle/nop/mutation probe**：现在只能说 v2 在 10 条旧轨迹上有区分度，不能说它在全新 rollout 上一定能抗 hacking。
5. **04/09 的 expected full 是否应为 supported**：目前按 preclinical established 设 supported；如果希望更保守，可以改成 inconclusive，但这会改变正向锚点。

## 8. 怎么复现

```bash
cd "$(git rev-parse --show-toplevel)"
# jobs/ 不进仓库；若本地没有完整 job tree，用下面三个变量指向保留的 v2 breakdown。
# REWARD_V2_05=... REWARD_V2_07=... REWARD_V2_10=... \
python3 bench/reward_v2_eval.py
```

脚本只读已有 `score_breakdown.json`，不调用 judge，不重跑 agent；输出 `docs/reward-v2-results.json`。05/07/10 的旧 `verifier/` 不在当前 job tree 中，脚本用 `REWARD_V2_05/07/10` 指向 `verifier_v2/score_breakdown.json`；`legacy_reward` 保留首次重评时的旧分数。真正跑 verifier 时，`tests/verify/run.py` 会写 `reward.json`（含 `reward_version: v2`、`legacy_reward`、四维、verdict、success 字段）和 `score_breakdown.json`（含 `reward_details`）。
