#!/usr/bin/env python3
"""Recompute the numbers cited in the report from saved primary extracts."""
import math
from pathlib import Path
from scipy import stats

def welch(m1, s1, n1, m2, s2, n2):
    se = math.sqrt(s1**2 / n1 + s2**2 / n2)
    diff = m1 - m2
    z = diff / se
    df = (s1**2 / n1 + s2**2 / n2) ** 2 / (
        (s1**2 / n1) ** 2 / (n1 - 1) + (s2**2 / n2) ** 2 / (n2 - 1)
    )
    p = 2 * stats.t.sf(abs(z), df)
    tc = stats.t.ppf(0.975, df)
    return diff, se, df, p, diff - tc * se, diff + tc * se

def two_prop(x1, n1, x2, n2):
    p1, p2 = x1 / n1, x2 / n2
    p = (x1 + x2) / (n1 + n2)
    se = math.sqrt(p * (1 - p) * (1 / n1 + 1 / n2))
    z = (p1 - p2) / se
    pval = math.erfc(abs(z) / math.sqrt(2))
    se_u = math.sqrt(p1 * (1 - p1) / n1 + p2 * (1 - p2) / n2)
    diff = p1 - p2
    return diff, z, pval, diff - 1.96 * se_u, diff + 1.96 * se_u

out = []
out.append("NCT00174915 recomputed contrasts (rounded counts from posted percentages)")
rows = {
    "week28_sua_lt6": (85, 208, 1, 99),
    "final_sua_lt6": (103, 263, 1, 127),
    "last3_sua_lt6": (59, 268, 0, 134),
    "flares_wk8_28": (109, 237, 62, 119),
}
for name, (a, na, b, nb) in rows.items():
    diff, z, p, lo, hi = two_prop(a, na, b, nb)
    out.append(
        f"{name}: allo {a}/{na} vs placebo {b}/{nb}; diff {100*diff:.2f} pp; "
        f"95% CI {100*lo:.2f} to {100*hi:.2f}; z {z:.3f}; two-sided p {p:.3e}"
    )
diff, se, df, p, lo, hi = welch(-34.4, 14.21, 208, -3.6, 13.85, 99)
out.append(
    f"week28 percent change allo vs placebo: {diff:.2f} (95% CI {lo:.2f} to {hi:.2f}); "
    f"Welch df {df:.1f}; p {p:.3e}"
)
text = "\n".join(out) + "\n"
Path("/app/analysis/results/recomputed_contrasts.txt").write_text(text)
print(text)
