"""Bridge Pan-UKBB urate (hg19) to FinnGen gout (GRCh38) through the Tin 2019 rsID map, then colocalise."""
import sys
sys.path.insert(0, '/app/analysis')
import numpy as np, pandas as pd
from scipy import stats
T = '/app/analysis/tables'

tin = pd.read_csv(f'{T}/tin2019_urate_XDH_region_hg19.tsv', sep=r'\s+')
tin['pos'] = tin.Pos_b37.astype(int)
tin['a1'] = tin.Allele1.str.upper(); tin['a2'] = tin.Allele2.str.upper()
tin['pair'] = tin.apply(lambda r: '_'.join(sorted([r.a1, r.a2])), axis=1)
bridge = {}
for _, r in tin.iterrows():
    bridge[(r.pos, r.pair)] = (r.RSID, r.a1, r.a2, r.Freq1, r.Effect, r.StdErr)

pan = pd.read_csv(f'{T}/region_panukbb_urate_chr2_31-32Mb.tsv', sep='\t')
pan['pos'] = pan.pos.astype(int)
for c in ['af_meta', 'beta_meta', 'se_meta', 'neglog10_pval_meta']:
    pan[c] = pd.to_numeric(pan[c], errors='coerce')
pan = pan.dropna(subset=['beta_meta', 'se_meta', 'neglog10_pval_meta'])
pan['p'] = 10**(-pan.neglog10_pval_meta)
pan['pair'] = pan.apply(lambda r: '_'.join(sorted([str(r.ref).upper(), str(r.alt).upper()])), axis=1)
pan['rsid'] = [bridge.get((p, q), (None,))[0] for p, q in zip(pan.pos, pan.pair)]
print(f'Pan-UKBB variants in window: {len(pan)}; with a Tin rsID bridge: {pan.rsid.notna().sum()}', flush=True)

fg = pd.read_csv(f'{T}/region_finngen_M13_GOUT_chr2_31-32Mb.tsv', sep='\t')
fg['pos'] = fg.pos.astype(int)
for c in ['pval', 'beta', 'sebeta', 'af_alt']:
    fg[c] = pd.to_numeric(fg[c], errors='coerce')
fg = fg.dropna(subset=['beta', 'sebeta', 'pval'])
fg['rsid'] = fg.rsids.astype(str).str.split('[,;]').str[0]
fg = fg.drop_duplicates(subset=['rsid', 'ref', 'alt'])

rows = []
for _, r in pan[pan.rsid.notna()].iterrows():
    o = fg[fg.rsid == r.rsid]
    if len(o) == 0:
        continue
    o = o.iloc[0]
    # align: Pan-UKBB effect is for alt allele; FinnGen effect is for alt allele
    if r.alt.upper() == o.alt.upper() and r.ref.upper() == o.ref.upper():
        sign = 1
    elif r.alt.upper() == o.ref.upper() and r.ref.upper() == o.alt.upper():
        sign = -1
    else:
        continue
    rows.append(dict(rsid=r.rsid, pos_hg19=r.pos, ref=r.ref, alt=r.alt, af_pan=r.af_meta,
                     beta_u=r.beta_meta, se_u=r.se_meta, p_u=r.p,
                     beta_g=sign*o.beta, se_g=o.sebeta, p_g=o.pval, af_fg=o.af_alt,
                     gene=o.nearest_genes))
d = pd.DataFrame(rows)
d.to_csv(f'{T}/bridge_panukbb_urate_finngen_gout.tsv', sep='\t', index=False)
print(f'matched variants: {len(d)}', flush=True)

XDH_hg19 = (31557186, 31637608)
d['inXDH'] = (d.pos_hg19 >= XDH_hg19[0]) & (d.pos_hg19 <= XDH_hg19[1])
print(f'  of which inside the XDH gene body: {d.inXDH.sum()}', flush=True)
print()
print('=== lead Pan-UKBB urate variants in the window and their FinnGen gout effects ===', flush=True)
print(d.nsmallest(8, 'p_u')[['rsid', 'pos_hg19', 'ref', 'alt', 'af_pan', 'beta_u', 'se_u', 'p_u', 'beta_g', 'se_g', 'p_g', 'gene', 'inXDH']].to_string(index=False))

print()
print('=== regional concordance (Pan-UKBB urate vs FinnGen gout) ===', flush=True)
dc = d[(d.af_pan >= 0.01) & (d.af_pan <= 0.99)]
rp = stats.pearsonr(dc.beta_u, dc.beta_g); rs_ = stats.spearmanr(dc.beta_u, dc.beta_g)
print(f'  common variants n={len(dc)}: Pearson r = {rp[0]:+.3f} (p={rp[1]:.2g}); Spearman rho = {rs_[0]:+.3f} (p={rs_[1]:.2g})')
w = 1/dc.se_g**2
b = (w*dc.beta_u*dc.beta_g).sum()/(w*dc.beta_u**2).sum(); se_b = np.sqrt(1/(w*dc.beta_u**2).sum())
print(f'  weighted slope of gout log-odds on urate effect (SD units) = {b:+.3f} (SE {se_b:.3f})')

def coloc(b1, s1, b2, s2, p1=1e-4, p2=1e-4, p12=1e-5, W=0.15**2):
    V1, V2 = s1**2, s2**2
    # Wakefield (2009) approximate Bayes factor: log ABF = 0.5*log(V/(V+W)) + 0.5*z^2*W/(V+W)
    l1 = 0.5*np.log(V1/(V1 + W)) + 0.5*(b1**2/V1)*W/(V1 + W)
    l2 = 0.5*np.log(V2/(V2 + W)) + 0.5*(b2**2/V2)*W/(V2 + W)
    m1, m2 = np.max(l1), np.max(l2)
    S1 = np.sum(np.exp(l1 - m1))*np.exp(m1); S2 = np.sum(np.exp(l2 - m2))*np.exp(m2)
    S12 = np.sum(np.exp(l1 - m1 + l2 - m2))*np.exp(m1 + m2)
    h = [1, p1*S1, p2*S2, p1*p2*S1*S2, p12*S12]
    tot = sum(h)
    return [x/tot for x in h]

print()
print('=== colocalisation, Pan-UKBB urate vs FinnGen gout (XDH window) ===', flush=True)
pp = coloc(dc.beta_u.values, dc.se_u.values, dc.beta_g.values, dc.se_g.values)
print(f'  n={len(dc)}: PP.H0={pp[0]:.3f} PP.H1={pp[1]:.3f} PP.H2={pp[2]:.3f} PP.H3={pp[3]:.3f} PP.H4={pp[4]:.3f}')
print('  (H4 = one shared causal variant; H3 = distinct causal variants)')
print()
print('=== single-instrument MR at the XDH lead variant ===', flush=True)
lead = d[d.rsid == 'rs45461698']
if len(lead):
    r = lead.iloc[0]
    b_u, s_u, b_g, s_g = r.beta_u, r.se_u, r.beta_g, r.se_g
    wr = b_g/b_u
    se_wr = np.sqrt((s_g/b_u)**2 + (b_g*s_u/b_u**2)**2)
    print(f'  rs45461698: urate beta(alt)={b_u:+.4f} (SE {s_u:.4f}) ; gout beta(alt)={b_g:+.4f} (SE {s_g:.4f})')
    print(f'  Wald ratio = {wr:+.3f} log-odds per 1 SD urate (SE {se_wr:.3f}) -> OR {np.exp(wr):.2f} (95% CI {np.exp(wr-1.96*se_wr):.2f} to {np.exp(wr+1.96*se_wr):.2f})')
