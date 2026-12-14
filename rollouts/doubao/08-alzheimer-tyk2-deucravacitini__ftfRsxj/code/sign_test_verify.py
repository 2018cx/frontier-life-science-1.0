# Recompute one-sided binomial sign tests of positive LATE coefficients from the
# saved per-gene SEA-AD association workbook (gene_level_LATE_associations.xlsx).
import openpyxl
from scipy.stats import binomtest

wb = openpyxl.load_workbook('/app/analysis/results/gene_level_LATE_associations.xlsx')
for ws in wb.worksheets:
    rows = list(ws.iter_rows(min_row=2, values_only=True))
    n = len(rows)
    pos = sum(1 for r in rows if r[1] > 0)
    p = binomtest(pos, n, 0.5, alternative='greater').pvalue
    print(f"{ws.title}: {pos}/{n} positive LATE coefficients, one-sided binomial p = {p:.3e}")
