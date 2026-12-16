"""Two-sample MR: serum urate (Tin 2019, n~457k) -> gout (Tin 2019 / FinnGen R9)."""
import sys
sys.path.insert(0, '/app/analysis')
import numpy as np, pandas as pd
from scipy import stats
T = '/app/analysis/tables'

inst = pd.read_csv(f'{T}/mr_instruments_urate.tsv', sep='\t')
inst['ea'] = inst.Allele1.str.upper(); inst['oa'] = inst.Allele2.str.upper()
inst['eaf'] = inst.Freq1; inst['bx'] = inst.Effect; inst['sx'] = inst.StdErr
inst = inst.rename(columns={'RSID': 'rsid'})
print(f'instruments: {len(inst)} (median F = {np.median((inst.bx/inst.sx)**2):.1f})', flush=True)

def load_tin_outcome():
    df = pd.read_csv(f'{T}/outcome_tin_gout_at_instruments.tsv', sep=r'\s+', header=None,
                     names=['Chr', 'Pos_b37', 'RSID', 'Allele1', 'Allele2', 'Freq1', 'Effect', 'StdErr', 'P-value', 'n_total_sum'])
    for c in ['Freq1', 'Effect', 'StdErr', 'P-value', 'n_total_sum']:
        df[c] = pd.to_numeric(df[c], errors='coerce')
    df['ea'] = df.Allele1.str.upper(); df['oa'] = df.Allele2.str.upper()
    return df.rename(columns={'RSID': 'rsid', 'Effect': 'by', 'StdErr': 'sy', 'P-value': 'py', 'Freq1': 'eaf_o', 'n_total_sum': 'n_o'})

def load_finngen_outcome():
    df = pd.read_csv(f'{T}/outcome_finngen_gout_at_instruments.tsv', sep='\t', header=None,
                     names=['chrom', 'pos', 'ref', 'alt', 'rsids', 'nearest_genes', 'pval', 'mlogp', 'beta', 'sebeta', 'af_alt', 'af_cases', 'af_controls'])
    for c in ['pval', 'beta', 'sebeta', 'af_alt']:
        df[c] = pd.to_numeric(df[c], errors='coerce')
    df = df.dropna(subset=['beta', 'sebeta', 'pval'])
    df['rsid'] = df.rsids.astype(str).str.split('[,;]').str[0]
    return df.rename(columns={'ref': 'oa', 'alt': 'ea', 'beta': 'by', 'sebeta': 'sy', 'pval': 'py', 'af_alt': 'eaf_o'})

def harmonise(exp, out):
    rows = []
    for _, r in exp.iterrows():
        o = out[out.rsid == r['rsid']]
        if len(o) == 0:
            continue
        o = o.iloc[0]
        if r['ea'] == o['ea'] and r['oa'] == o['oa']:
            sign = 1
        elif r['ea'] == o['oa'] and r['oa'] == o['ea']:
            sign = -1
        else:
            continue
        rows.append(dict(rsid=r['rsid'], chrom=r['Chr'], pos=r['pos'], ea=r['ea'], oa=r['oa'], eaf=r['eaf'],
                         bx=r['bx'], sx=r['sx'], by=sign*o['by'], sy=o['sy'], py=o['py'], eaf_o=o['eaf_o'], n_o=o.get('n_o', np.nan)))
    return pd.DataFrame(rows)

def ivw(d):
    w = 1/d.sy**2
    b = (w*d.bx*d.by).sum()/(w*d.bx**2).sum()
    se_f = np.sqrt(1/(w*d.bx**2).sum())
    q = (w*(d.by - b*d.bx)**2).sum(); df_ = len(d)-1
    qp = 1 - stats.chi2.cdf(q, df_)
    se_r = se_f*np.sqrt(max(q/df_, 1))
    return b, se_f, se_r, q, qp

def egger(d):
    w = 1/d.sy**2
    X = np.column_stack([np.ones(len(d)), d.bx]); W = np.diag(w)
    cov = np.linalg.inv(X.T @ W @ X); est = cov @ (X.T @ W @ d.by); se = np.sqrt(np.diag(cov))
    q = (w*(d.by - X @ est)**2).sum(); qp = 1 - stats.chi2.cdf(q, len(d)-2)
    return est[0], se[0], est[1], se[1], q, qp

def wmedian(d, nboot=2000, seed=1):
    rng = np.random.default_rng(seed); w = 1/d.sy**2
    def med(rr, ww):
        o = np.argsort(rr); rr = rr[o]; ww = ww[o]
        return rr[np.searchsorted(np.cumsum(ww)/ww.sum(), 0.5)]
    est = med((d.by/d.bx).values, w.values)
    boots = [med((d.by.values + rng.normal(0, d.sy.values))/(d.bx.values + rng.normal(0, d.sx.values)), w.values) for _ in range(nboot)]
    return est, float(np.std(boots))

def report(d, name):
    print(f'\n=== {name}: {len(d)} harmonised instruments ===', flush=True)
    if len(d) < 5:
        print('  too few instruments'); return
    b, sef, ser, q, qp = ivw(d)
    print(f'  IVW (fixed)  : beta = {b:+.4f} log-odds per 1 mg/dL urate (SE {sef:.4f}, p = {2*(1-stats.norm.cdf(abs(b/sef))):.3g})')
    print(f'  IVW (random) : beta = {b:+.4f} (SE {ser:.4f}); Q = {q:.1f} on {len(d)-1} df, p = {qp:.3g}')
    print(f'                OR per 1 mg/dL = {np.exp(b):.3f} (95% CI {np.exp(b-1.96*ser):.3f} to {np.exp(b+1.96*ser):.3f})')
    i0, se0, b1, se1, q2, qp2 = egger(d)
    print(f'  MR-Egger     : intercept = {i0:+.4f} (SE {se0:.4f}, p = {2*(1-stats.norm.cdf(abs(i0/se0))):.3g}); slope = {b1:+.4f} (SE {se1:.4f})')
    wm, wse = wmedian(d)
    print(f'  Weighted median: beta = {wm:+.4f} (SE {wse:.4f}); OR = {np.exp(wm):.3f} (95% CI {np.exp(wm-1.96*wse):.3f} to {np.exp(wm+1.96*wse):.3f})')
    # Steiger directionality
    r_exp = (d.bx/d.sx)**2
    r_out = (d.by/d.sy)**2
    print(f'  median r2 exposure = {np.median(r_exp):.3f}, median r2 outcome = {np.median(r_out):.4f}; '
          f'instruments with r2_exp > r2_out: {(r_exp > r_out).sum()}/{len(d)}')

tin = load_tin_outcome(); fg = load_finngen_outcome()
print('rows extracted: tin gout', len(tin), '| finngen gout', len(fg), flush=True)
d_tin = harmonise(inst, tin); d_fg = harmonise(inst, fg)
d_tin.to_csv(f'{T}/mr_harmonised_tin_gout.tsv', sep='\t', index=False)
d_fg.to_csv(f'{T}/mr_harmonised_finngen_gout.tsv', sep='\t', index=False)
report(d_tin, 'urate -> gout (Tin 2019 gout GWAS; overlapping cohorts)')
report(d_fg, 'urate -> gout (FinnGen R9 M13_GOUT; 8,489 cases / 240,862 controls)')

# leave-one-out at the XDH locus and the strongest locus
if len(d_fg) > 10:
    print('\n--- leave-one-out (FinnGen outcome): effect of dropping the XDH region instrument ---', flush=True)
    xdh = d_fg[(d_fg.chrom.astype(str).str.replace('chr', '') == '2') & (d_fg.pos > 31500000) & (d_fg.pos < 31700000)]
    print('XDH-region instruments:', xdh[['rsid', 'pos', 'bx', 'by', 'py']].to_string(index=False), flush=True)
    if len(xdh):
        dd = d_fg[~d_fg.rsid.isin(xdh.rsid)]
        b, sef, ser, q, qp = ivw(dd)
        print(f'  IVW without XDH region: beta = {b:+.4f} (SE {ser:.4f}); OR = {np.exp(b):.3f} ({np.exp(b-1.96*ser):.3f}-{np.exp(b+1.96*ser):.3f})')
