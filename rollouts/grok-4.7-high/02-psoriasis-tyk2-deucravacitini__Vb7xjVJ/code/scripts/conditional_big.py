import csv, math
import numpy as np
import pysam

big = {}
with open('/app/data/raw/gwas/GCST90984669_chr19_tyk2.tsv') as f:
    for rec in csv.DictReader(f, delimiter='\t'):
        pos = int(rec['base_pair_location'])
        rec['pos'] = pos
        rec['beta'] = float(rec['beta'])
        rec['se'] = float(rec['standard_error'])
        rec['p'] = float(rec['p_value'])
        big.setdefault(pos, []).append(rec)

focus = [10463118, 10469975, 10475652, 10427721, 10477067, 10492274, 10462513, 10459969, 10466123]
url = 'https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr19.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz'
idx = '/app/data/raw/gwas/chr19.phase3.vcf.gz.tbi'
vf = pysam.VariantFile(url, index_filename=idx)
eur = set(open('/app/data/raw/gwas/eur_samples.txt').read().split())
eur_names = [s for s in vf.header.samples if s in eur]
geno = {}
for rec in vf.fetch('19', min(focus) - 2000, max(focus) + 2000):
    if rec.pos not in focus:
        continue
    if not rec.alts or len(rec.alts) != 1:
        continue
    if len(rec.ref) != 1 or len(rec.alts[0]) != 1:
        continue
    arr = []
    miss = 0
    for name in eur_names:
        gt = rec.samples[name]['GT']
        if gt is None or None in gt:
            arr.append(np.nan)
            miss += 1
        else:
            arr.append(float(gt[0] + gt[1]))
    arr = np.array(arr, dtype=float)
    if miss / len(arr) > 0.05:
        continue
    arr = np.where(np.isfinite(arr), arr, np.nanmean(arr))
    geno[rec.pos] = (rec.ref, rec.alts[0], arr, float(arr.mean()) / 2.0)

def pick(pos):
    return min(big[pos], key=lambda r: r['p'])

def effect_dosage(rec):
    ref, alt, d, af = geno[rec['pos']]
    ea, oa = rec['effect_allele'], rec['other_allele']
    if ea == alt and oa == ref:
        return d
    if ea == ref and oa == alt:
        return 2 - d
    return None

def p_from_z(z):
    from math import erfc, sqrt
    return float(erfc(abs(z) / sqrt(2)))

def cond(target_pos, cond_positions):
    positions = [target_pos] + list(cond_positions)
    D, Z, names = [], [], []
    for pos in positions:
        rec = pick(pos)
        d = effect_dosage(rec)
        if d is None:
            return None
        D.append(d)
        Z.append(rec['beta'] / rec['se'])
        names.append(rec['rsid'])
    R = np.corrcoef(np.vstack(D))
    rjs = R[0, 1:]
    Rss = R[1:, 1:]
    zS = np.array(Z[1:], dtype=float)
    inv = np.linalg.pinv(Rss)
    num = Z[0] - float(rjs @ inv @ zS)
    den = math.sqrt(max(1e-12, 1 - float(rjs @ inv @ rjs)))
    zc = num / den
    return names, zc, p_from_z(zc), R[0]

lines = []
lines.append(f'EUR {len(eur_names)} genotyped {sorted(geno)}')
tests = [
    (10463118, []),
    (10469975, [10463118]),
    (10475652, [10463118]),
    (10475652, [10463118, 10469975]),
    (10469975, [10463118, 10475652]),
    (10463118, [10475652, 10469975]),
    (10427721, [10463118]),
    (10477067, [10475652]),
    (10492274, [10463118]),
    (10462513, [10463118]),
    (10466123, [10463118, 10475652]),
    (10463118, [10427721]),
    (10469975, [10427721]),
    (10475652, [10427721, 10469975]),
]
for t, cs in tests:
    if t not in geno or any(c not in geno for c in cs):
        lines.append(f'missing {t} {cs}')
        continue
    rec = pick(t)
    if not cs:
        z = rec['beta'] / rec['se']
        lines.append(f"marginal {rec['rsid']} EA={rec['effect_allele']} beta={rec['beta']:.4f} se={rec['se']:.4f} z={z:.2f} p={rec['p']:.3e} OR={math.exp(rec['beta']):.3f}")
        continue
    res = cond(t, cs)
    if res is None:
        lines.append(f'fail {t}')
        continue
    names, zc, pc, row = res
    lines.append(f"{names[0]} | {names[1:]} z_cond={zc:.2f} p_cond={pc:.3e} marginal_p={rec['p']:.3e} beta={rec['beta']:.4f} corr={[round(float(x),3) for x in row]}")

# sign concordance
tsoi = {}
with open('/app/analysis/tables/tsoi2012_tyk2_window.tsv') as f:
    for rec in csv.DictReader(f, delimiter='\t'):
        tsoi.setdefault(int(rec['pos']), []).append(rec)
for pos in [10463118, 10469975, 10475652, 10427721]:
    b = pick(pos)
    ts = min(tsoi[pos], key=lambda r: float(r['p']))
    tb = float(ts['beta'])
    if ts['effect_allele'] != b['effect_allele']:
        tb = -tb
    lines.append(f"concord {b['rsid']} tsoi_aligned_beta={tb:.4f} tsoi_p={float(ts['p']):.3e} big_beta={b['beta']:.4f} big_p={b['p']:.3e} same={tb*b['beta']>0}")

text = '\n'.join(lines) + '\n'
open('/app/analysis/tables/conditional_big.txt', 'w').write(text)
print(text)
