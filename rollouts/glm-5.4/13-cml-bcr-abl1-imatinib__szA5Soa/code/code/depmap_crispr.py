"""Disease->target link from raw/processed DepMap 24Q4 CRISPR data.
(1) CML lines are identified from Model.csv (OncotreePrimaryDisease), never from a target annotation.
(2) Chronos gene-effect (negative = depletion on knockdown; 0 = no effect; -1 ~ median common essential) for ABL1
    in CML lines is compared with (a) all other lines, (b) the non-essential control gene set, (c) the common-essential set.
(3) Controls: BCR (5' fusion partner, not a kinase) and KIT dependency in GIST lines (another receptor-tyrosine-kinase addiction).
(4) Fusion calls: BCR::ABL1 junction reads per CML line from OmicsFusionFiltered.csv."""
import pandas as pd, numpy as np, json, sys
D='/app/data/raw/depmap/'
m=pd.read_csv(D+'Model.csv', low_memory=False)
print('models', len(m)); cols=[c for c in m.columns if 'Oncotree' in c or c in ('ModelID','PatientID','PatientAge','Sex')]; print(cols)
dcol='OncotreePrimaryDisease'
cml=m[m[dcol].astype(str).str.contains('Chronic Myeloid', case=False)]
print('\nCML models:', len(cml)); print(cml[['ModelID','PatientID',dcol,'OncotreeSubtype' if 'OncotreeSubtype' in cml else dcol]].to_string())
ge=pd.read_csv(D+'CRISPRGeneEffect.csv', index_col=0)
ge.columns=[c.split(' ',1)[0] for c in ge.columns]
def gv(g): return ge[g] if g in ge.columns else None
ne=pd.read_csv(D+'AchillesNonessentialControls.csv'); ce=pd.read_csv(D+'AchillesCommonEssentialControls.csv')
print('control files columns:', list(ne.columns)[:3], len(ne), '|', list(ce.columns)[:3], len(ce))
necol=[c for c in ne.columns if 'symbol' in c.lower() or 'gene' in c.lower()][0]; cecol=[c for c in ce.columns if 'symbol' in c.lower() or 'gene' in c.lower()][0]
genes_ne=[g for g in ne[necol] if g in ge.columns]; genes_ce=[g for g in ce[cecol] if g in ge.columns]
rows=[]
isCML=ge.index.isin(cml.ModelID)
out={}
for g in ['ABL1','BCR','ABL2','KIT','PDGFRA','GATA1','MYC','RPL3']:
    s=gv(g)
    if s is None: print('missing', g); continue
    c=s[isCML & s.index.isin(s.dropna().index)]; o=s[~isCML].dropna()
    rank=(o<c.mean()).mean()*100  # percentile of CML mean among other lines (lower = more dependent)
    out[g]={'n_cml':int(len(c)), 'cml_mean':round(float(c.mean()),3), 'cml_values':{k:round(float(v),3) for k,v in c.items()},
            'other_mean':round(float(o.mean()),3), 'other_sd':round(float(o.std()),3), 'cml_percentile_among_other_lines':round(float(rank),2),
            'n_other_more_dependent_than_cml_mean':int((o<c.mean()).sum()), 'n_other':int(len(o))}
    print(g, out[g]['n_cml'], 'CML mean', out[g]['cml_mean'], 'others mean', out[g]['other_mean'], 'sd', out[g]['other_sd'], 'pctile', out[g]['percentile' if 'percentile' in out[g] else 'cml_percentile_among_other_lines'], 'n_other_more_dep', out[g]['n_other_more_dependent_than_cml_mean'])
# control distributions: mean effect of non-essential genes vs CML ABL1
ne_mean_per_line=ge[genes_ne].mean(axis=1); ce_mean_per_line=ge[genes_ce].mean(axis=1)
print('\nnon-essential genes used', len(genes_ne), 'mean effect across lines', round(ne_mean_per_line.mean(),3), 'sd', round(ne_mean_per_line.std(),3))
print('common-essential genes used', len(genes_ce), 'mean effect across lines', round(ce_mean_per_line.mean(),3))
if gv('ABL1') is not None:
    a=gv('ABL1')
    print('ABL1 effect all lines: mean', round(a.mean(),3), 'sd', round(a.std(),3), 'n<-0.5:', int((a<-0.5).sum()), 'of', int(a.notna().sum()))
    print('CML lines ABL1:', out['ABL1']['cml_values'])
    print('CML lines BCR :', out['BCR']['cml_values'] if 'BCR' in out else None)
    # z-score of CML ABL1 effect vs non-essential gene distribution (per line, matched)
    zz=[]
    for mid in cml.ModelID:
        if mid in ge.index and not np.isnan(ge.at[mid,'ABL1']):
            v=ge.loc[mid, genes_ne].dropna(); zz.append((mid, round(float((ge.at[mid,'ABL1']-v.mean())/v.std()),2)))
    print('CML ABL1 z vs same-line nonessential genes:', zz)
    out['z_vs_nonessential']=zz
# KIT in GIST as a positive-control paradigm
if dcol in m and 'KIT' in ge.columns:
    gist=m[m[dcol].astype(str).str.contains('Gastrointestinal Stromal', case=False)].ModelID
    k=ge.loc[ge.index.isin(gist),'KIT'].dropna(); o=ge.loc[~ge.index.isin(gist),'KIT'].dropna()
    print('GIST lines', len(gist), 'KIT effect mean', round(k.mean(),3), 'vs others', round(o.mean(),3), 'pctile', round((o<k.mean()).mean()*100,2))
    out['KIT_GIST']={'n':int(len(k)),'gist_mean':round(float(k.mean()),3),'other_mean':round(float(o.mean()),3),'pctile':round(float((o<k.mean()).mean()*100),2)}
# fusion calls
try:
    fu=pd.read_csv(D+'OmicsFusionFiltered.csv')
    print('\nfusion table columns:', list(fu.columns)[:12], len(fu))
    gcol=[c for c in fu.columns if c.lower() in ('gene_1','gene1','first_gene','gene_a')][0] if any(c.lower() in ('gene_1','gene1','first_gene','gene_a') for c in fu.columns) else None
    mask=fu.astype(str).apply(lambda r: ('BCR' in r.values) and ('ABL1' in r.values), axis=1)
    sub=fu[mask]
    print(sub.head(20).to_string())
    out['fusions']=sub.to_dict('records')
except Exception as e: print('fusion file not available', e)
json.dump(out, open('/app/analysis/tables/depmap_crispr_summary.json','w'), indent=1, default=str)
