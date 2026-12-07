# Frontier Life Science Bench 1.0 Seed — conference slides

A bilingual, 8-slide, 16:9 deck for talks, lab meetings, and poster-adjacent presentations.
Every page is available as a vector PDF page and as a **2880 × 1620 PNG** suitable for a
projector, a printed poster, or a social post.

The deck deliberately ends on the limitation, not on a leaderboard claim:

> **This is a preliminary seed release.** The formal version will add more tasks, multi-annotator
> adjudication, deterministic evidence audits, oracle / no-op / mutation probes, and fresh rollouts.

## Decks

| Language | PDF | PNG frames |
|---|---|---|
| English | [`frontier-life-science-1.0-en.pdf`](frontier-life-science-1.0-en.pdf) | [`en/`](en) |
| 中文 | [`frontier-life-science-1.0-zh.pdf`](frontier-life-science-1.0-zh.pdf) | [`zh/`](zh) |

## Narrative

1. **Title** — *Frontier Life Science Bench 1.0*: can a frontier harness prove disease–target–drug relationships without reading the answer?
2. **Why** — *Retrieval is not proof.* The paper and answer databases are withheld; the agent must build the case from raw data.
3. **Design** — *10 tasks, 8 diseases, 5 regimes.* Small enough to diagnose, diverse enough to expose failure modes.
4. **Reward** — *Reward v2 separates three objects.* Scientific truth is an audit field; expected verdict is the training label; actual verdict is what the agent concluded.
5. **Results** — *Not solved: 0/10 positive.* Mean reward 0.803; 6/10 calibrated negative; 4/10 near miss or no report.
6. **Diagnosis** — *The second link is the bottleneck.* Disease-side signal is easier to find than direct target–drug engagement; task 07 is the docking-only warning.
7. **Status** — *A seed release, not a leaderboard.* What the current release is, and what the formal version must add.
8. **Contribute** — *Add a task. Break the benchmark.* New scientific tasks, not more prompt variants.

## Slide files

| # | English | 中文 |
|---:|---|---|
| 01 | [Title](en/slide-01.png) | [标题](zh/slide-01.png) |
| 02 | [Why](en/slide-02.png) | [为什么](zh/slide-02.png) |
| 03 | [Design](en/slide-03.png) | [设计](zh/slide-03.png) |
| 04 | [Reward](en/slide-04.png) | [Reward](zh/slide-04.png) |
| 05 | [Results](en/slide-05.png) | [结果](zh/slide-05.png) |
| 06 | [Diagnosis](en/slide-06.png) | [诊断](zh/slide-06.png) |
| 07 | [Status & roadmap](en/slide-07.png) | [版本定位与路线图](zh/slide-07.png) |
| 08 | [Contribute](en/slide-08.png) | [贡献](zh/slide-08.png) |

## Rebuild

The deck is drawn with ReportLab and rasterized with PyMuPDF. From the repository root:

```bash
/tmp/report-venv/bin/python docs/build_slides.py
```

The builder reads `docs/reward-v2-results.json`; it does not hand-copy the ten rewards.
