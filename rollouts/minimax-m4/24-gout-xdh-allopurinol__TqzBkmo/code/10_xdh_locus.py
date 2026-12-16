"""XDH-locus analysis: urate vs gout, single-instrument MR, colocalisation, power."""
import sys
sys.path.insert(0, '/app/analysis')
import numpy as np, pandas as pd
from scipy import stats
T = '/app/analysis/tables'

def load_tin(p):
    df = pd.read_csv(p, sep=r'\s+')
    for c in ['Freq1', 'Effect', 'StdErr', 'P-value', 'n_total_sum']:
        df[c] = pd.to_numeric(df[c], errors='coerce')
    df['pos'] = df['Pos_b37'].astype(int)
    df['key'] = df.pos.astype(str) + '_' + df.Allele1.str.upper() + '_' + df.Allele2.str.upper()
    return df

u = load_tin(f'{T}/tin2019_urate_XDH_region_hg19.tsv')
g = load_tin(f'{T}/tin2019_gout_XDH_region_hg19.tsv')
pan = pd.read_csv(f'{T}/region_panukbb_urate_chr2_31-32Mb.tsv', sep='\t')
pan['pos'] = pan.pos.astype(int)
for c in ['af_meta', 'beta_meta', 'se_meta', 'neglog10_pval_meta']:
    pan[c] = pd.to_numeric(pan[c], errors='coerce')
pan['p'] = 10**(-pan.neglog10_pval_meta)
fg = pd.read_csv(f'{T}/region_finngen_M13_GOUT_chr2_31-32Mb.tsv', sep='\t')
fg['pos'] = fg.pos.astype(int)
for c in ['pval', 'beta', 'sebeta', 'af_alt']:
    fg[c] = pd.to_numeric(fg[c], errors='coerce')

print('=== 1. The lead urate variant rs45461698 (hg19 chr2:31,570,917 T>C; intronic in XDH) ===', flush=True)
print('Pan-UKBB urate (n=420,090, IRNT SD units):')
r = pan[pan.pos == 31570917].iloc[0]
print(f"  ref={r.ref} alt={r.alt} af_alt={r.af_meta:.4f} beta(alt)={r.beta_meta:+.4f} se={r.se_meta:.4f} p={r.p:.3g}")
print('Tin 2019 urate (n=149,747 at this variant; mg/dL):')
r = u[u.RSID == 'rs45461698'].iloc[0]
print(f"  coded allele {r.Allele1}/{r.Allele2} freq={r.Freq1:.4f} beta={r.Effect:+.4f} se={r.StdErr:.4f} p={r['P-value']:.3g}")
print('Tin 2019 gout (n=203,551 at this variant; log-odds):')
r = g[g.RSID == 'rs45461698'].iloc[0]
print(f"  coded allele {r.Allele1}/{r.Allele2} freq={r.Freq1:.4f} beta={r.Effect:+.4f} se={r.StdErr:.4f} p={r['P-value']:.3g}")
print('FinnGen R9 M13_GOUT (8,489 cases / 240,862 controls; log-odds):')
sub = fg[fg.rsids.astype(str).str.contains('rs45461698', na=False)]
print(sub[['pos', 'ref', 'alt', 'rsids', 'nearest_genes', 'beta', 'sebeta', 'pval', 'af_alt']].to_string(index=False) if len(sub) else '  not found in the fetched FinnGen region', flush=True)

print()
print('=== 2. Regional effect concordance (Tin urate vs Tin gout, 4,173 shared variants) ===', flush=True)
m = u.merge(g, on='key', suffixes=('_u', '_g'))
m['maf'] = np.minimum(m.Freq1_u, 1 - m.Freq1_u)
mc = m[m.maf >= 0.01]
r_p = stats.pearsonr(mc.Effect_u, mc.Effect_g)
r_s = stats.spearmanr(mc.Effect_u, mc.Effect_g)
print(f'  common variants (MAF>=1%): n={len(mc)}  Pearson r = {r_p[0]:+.3f} (p={r_p[1]:.2g}); Spearman rho = {r_s[0]:+.3f} (p={r_s[1]:.2g})')
# slope of gout on urate (weighted by 1/se_g^2)
w = 1/mc.StdErr_g**2
b = (w*mc.Effect_u*mc.Effect_g).sum()/(w*mc.Effect_u**2).sum()
se_b = np.sqrt(1/(w*mc.Effect_u**2).sum())
print(f'  weighted slope of gout log-odds on urate effect = {b:+.3f} (SE {se_b:.3f})')

print()
print('=== 3. Colocalisation (Wakefield ABF, single causal variant per trait) ===', flush=True)
def abf(beta, se, W=0.15**2):
    V = se**2
    return np.log(0.15/np.sqrt(V + W)) + 0.5*beta**2/(V + W)*0  # placeholder
def logabf(beta, se, W=0.15**2):
    V = se**2
    return 0.5*np.log(W/(V + W)) + 0.5*beta**2/(V + W) - 0.5*beta**2/V*0
def coloc(b1, s1, b2, s2, p1=1e-4, p2=1e-4, p12=1e-5, W=0.15**2):
    V1, V2 = s1**2, s2**2
    # Wakefield (2009) approximate Bayes factor: log ABF = 0.5*log(V/(V+W)) + 0.5*z^2*W/(V+W)
    l1 = 0.5*np.log(V1/(V1 + W)) + 0.5*(b1**2/V1)*W/(V1 + W)
    l2 = 0.5*np.log(V2/(V2 + W)) + 0.5*(b2**2/V2)*W/(V2 + W)
    m1 = np.max(l1); m2 = np.max(l2)
    S1 = np.sum(np.exp(l1 - m1)); S2 = np.sum(np.exp(l2 - m2))
    S12 = np.sum(np.exp(l1 - m1 + l2 - m2))
    # scale back
    S1 *= np.exp(m1); S2 *= np.exp(m2); S12 *= np.exp(m1 + m2)
    h0 = 1
    h1 = p1*S1; h2 = p2*S2; h3 = p1*p2*S1*S2; h4 = p12*S12
    tot = h0 + h1 + h2 + h3 + h4
    return dict(PP0=h0/tot, PP1=h1/tot, PP2=h2/tot, PP3=h3/tot, PP4=h4/tot)

for label, d1, d2 in [('Tin urate vs Tin gout (regional)', (mc.Effect_u.values, mc.StdErr_u.values), (mc.Effect_g.values, mc.StdErr_g.values))]:
    res = coloc(d1[0], d1[1], d2[0], d2[1])
    print(f'  {label}: ' + ' '.join(f'{k}={v:.3f}' for k, v in res.items()))

# Pan-UKBB urate vs FinnGen gout needs matching by position: lift hg19->hg38 with the Ensembl map
print()
print('=== 4. Power for the XDH-locus single-instrument test (gout) ===', flush=True)
for name, beta_u, se_u, af in [('Pan-UKBB rs45461698 (SD units)', -0.0799, 0.01106, 0.0113)]:
    # implied gout log-odds per unit of the exposure if OR per 1 mg/dL = 3.41 and 1 SD ~ 1.5 mg/dL
    for sd in [1.3, 1.5, 1.8]:
        lo = np.log(3.41)*sd   # log-odds per SD of urate
        eff = lo*abs(beta_u)   # log-odds for the allele
        ncase, nctrl = 8489, 240862
        se_g = np.sqrt(1/(2*ncase*af*(1-af)) + 1/(2*nctrl*af*(1-af)))
        z = abs(eff)/se_g
        print(f'  if urate SD = {sd} mg/dL: expected log-odds = {eff:+.3f} (OR {np.exp(eff):.3f}), SE = {se_g:.3f}, power at alpha=0.05 = {1-stats.norm.cdf(1.96-z):.3f}')
