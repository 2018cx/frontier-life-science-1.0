"""Statistics for positional enrichment and pocket/variant overlap."""
import numpy as np
from scipy import stats


def in_region(pos, ranges):
    return [any(a <= p <= b for a, b in ranges) for p in pos]


def domain_enrichment(positions, ranges, length):
    """One-sided binomial test: are more variants inside `ranges` than expected uniformly?"""
    inside = int(sum(in_region(positions, ranges)))
    n = len(positions)
    region_len = int(sum(min(b, length) - a + 1 for a, b in ranges))
    p = region_len / length
    res = stats.binomtest(inside, n, p, alternative="greater")
    return {"n": n, "inside": inside, "outside": n - inside, "region_length": region_len,
            "fraction_inside": round(inside / n, 4) if n else None,
            "expected_fraction": round(p, 4), "fold": round((inside / n) / p, 2) if n and p else None,
            "p_binomial_greater": res.pvalue}


def compare_sets(pos_a, pos_b, ranges):
    """Fisher exact test (two-sided) for region membership of two variant sets."""
    a_in = int(sum(in_region(pos_a, ranges)))
    b_in = int(sum(in_region(pos_b, ranges)))
    table = [[a_in, len(pos_a) - a_in], [b_in, len(pos_b) - b_in]]
    odds, p = stats.fisher_exact(table)
    return {"table_rows_A_B": table, "odds_ratio": float(odds), "p_fisher": float(p)}


def overlap_test(set_a, set_b, universe):
    """Hypergeometric test for overlap of two position sets within `universe` positions."""
    M = len(universe)
    k = len(set(set_a) & set(set_b))
    n = len(set(set_a) & set(universe))
    N = len(set(set_b) & set(universe))
    p = stats.hypergeom.sf(k - 1, M, N, n)
    return {"universe": M, "overlap": k, "size_a_in_universe": n, "size_b_in_universe": N,
            "p_hypergeom_ge": float(p)}
