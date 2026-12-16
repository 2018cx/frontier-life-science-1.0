"""Compute treatment effects (with 95% CI) from ClinicalTrials.gov aggregate results."""
import sys, json, math
sys.path.insert(0, '/app/analysis')
import numpy as np, pandas as pd
from scipy import stats

def rd_ci(a, na, b, nb):
    """risk difference (a-b) with Wald 95% CI; a,b are percentages"""
    p1, p2 = a/100, b/100
    d = p1 - p2
    se = math.sqrt(p1*(1-p1)/na + p2*(1-p2)/nb)
    return d*100, (d-1.96*se)*100, (d+1.96*se)*100, d/se if se else float('nan')

def md_ci(m1, s1, n1, m2, s2, n2):
    d = m1 - m2
    se = math.sqrt(s1**2/n1 + s2**2/n2)
    return d, d-1.96*se, d+1.96*se, d/se

print('=== APEX (NCT00174915): allopurinol vs placebo, randomised triple-blind ===')
print('--- % with sUA < 6.0 mg/dL at week 28 ---')
d, lo, hi, z = rd_ci(41, 208, 1, 99)
print(f'  allopurinol 41% (n=208) vs placebo 1% (n=99): RD = {d:+.1f} pp (95% CI {lo:+.1f} to {hi:+.1f}), z = {z:.2f}')
print('--- % with last three sUA < 6.0 mg/dL (primary) ---')
d, lo, hi, z = rd_ci(22, 268, 0, 134)
print(f'  allopurinol 22% (n=268) vs placebo 0% (n=134): RD = {d:+.1f} pp (95% CI {lo:+.1f} to {hi:+.1f})')
print('--- mean % change in sUA at week 28 ---')
d, lo, hi, z = md_ci(-34.4, 14.21, 208, -3.6, 13.85, 99)
print(f'  allopurinol -34.4% (SD 14.21, n=208) vs placebo -3.6% (SD 13.85, n=99): diff = {d:+.1f} pp (95% CI {lo:+.1f} to {hi:+.1f}), z = {z:.1f}')
print('--- % requiring treatment for a gout flare, weeks 8-28 ---')
d, lo, hi, z = rd_ci(46, 237, 52, 119)
print(f'  allopurinol 46% (n=237) vs placebo 52% (n=119): RD = {d:+.1f} pp (95% CI {lo:+.1f} to {hi:+.1f}), z = {z:.2f}')
print('--- tophus size, median % change at week 28 (subset with palpable tophi) ---')
print('  allopurinol -31.5% (n=46) vs placebo -52.0% (n=21); medians, IQRs overlap (see table)')

print()
print('=== FACT (NCT00102440): allopurinol 300 mg vs febuxostat 80/120 mg, randomised triple-blind ===')
for wk, v, n in [('week 28', -34.8, 199), ('week 52', -34.8, 178), ('final visit', -33.0, 242)]:
    print(f'  allopurinol mean % change in sUA at {wk}: {v}% (n={n})')
print('  % with last three sUA<6.0: allopurinol 21% (n=251) vs febuxostat 80 mg 53% (n=255) vs 120 mg 62% (n=250)')
print('  tophus size median % change: week 28 -28.6% (n=33), week 52 -49.7% (n=30), final -39.6% (n=44)')
print('  flares weeks 8-52: see table')

print()
print('=== NCT01451645: colchicine vs placebo during the first 16 weeks of allopurinol ===')
print('  allopurinol + placebo: mean 1.1 flares/patient (SD 1.90, n=41); 43.9% >=1 flare (95% CI 28.5-60.3); 24.4% >=2 flares; 6.6 flare-days')
print('  allopurinol + colchicine: mean 0.3 flares/patient (SD 0.56, n=41); 24.4% >=1 flare (95% CI 12.4-40.3); 4.9% >=2 flares; 1.6 flare-days')
d, lo, hi, z = md_ci(1.1, 1.90, 41, 0.3, 0.56, 41)
print(f'  difference in mean flares: {d:+.2f} (95% CI {lo:+.2f} to {hi:+.2f}), z = {z:.2f}')

print()
print('=== NCT02956278: single 300 mg allopurinol dose in healthy volunteers (PK/PD) ===')
print('  oxypurinol AUC(0-24h) mcg*hr/mL: CC 95.9 (SD 25.1, n=9), CA 99.1 (SD 30.1, n=7), AA 108.5 (SD 36.1, n=3)')
print('  oxypurinol renal clearance L/h: CC 1.9 (SD 1.2), CA 1.4 (SD 0.5), AA 1.6 (SD 0.9)')
print('  max % change in uric acid at 24 h (as recorded): CC 26.8 (SD 5.9), CA 23.8 (SD 7.0), AA 21.4 (SD 2.5)')
