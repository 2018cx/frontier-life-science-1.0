"""Reproduce the quantitative claims in /app/proof/report.md from downloaded raw/near-raw archives."""
from pathlib import Path
import csv, gzip, io, json, re, tarfile
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path('/app')
OUT = ROOT / 'analysis/tables'
OUT.mkdir(exist_ok=True)

def lines(file):
    with open(file) as f:
        print(f.read(), end='')

def series_matrix(path):
    f = gzip.open(path, 'rt') if str(path).endswith('.gz') else open(path)
    meta = {}
    for line in f:
        if line.startswith('!series_matrix_table_begin'):
            break
        if line.startswith('!Sample_') or line.startswith('!Series_overall_design'):
            key, *values = next(csv.reader([line], delimiter='\t'))
            meta[key[1:-1]] = [x.strip('"') for x in values]
    table = pd.read_csv(f, sep='\t', index_col=0)
    f.close()
    return meta, table

# A. Donor-level expression from raw expression matrices; no author conclusions are imported.
summary = []
fpkm_a = pd.read_csv(ROOT / 'data/raw/geo/GSE52778_FPKM.txt.gz', sep=r'\s', engine='python').set_index('gene_id')
fpkm_b = pd.read_csv(ROOT / 'data/raw/geo/GSE58434_FPKM.txt.gz', sep='\t').set_index('gene_id')
meta_b, arr = series_matrix(ROOT / 'data/raw/geo/GSE35643_series_matrix.txt.gz')
ann = pd.read_csv(ROOT / 'data/raw/geo/GPL6244.annot.gz', sep='\t', skiprows=27, low_memory=False)
lookup = ann.dropna(subset=['Gene symbol']).groupby('Gene symbol')['ID'].apply(list).to_dict()
array_smoke = []
for gene, ids in lookup.items():
    if gene in ['ADRB1', 'ADRB2']:
        found = arr.loc[[str(x) for x in ids if str(x) in arr.index]]
        for sample in arr.columns:
            array_smoke.append({'gene': gene, 'probe_ids': ';'.join(map(str, ids)), 'sample': sample,
                                'intensity': float(found[sample].mean()) if len(found) else np.nan})
pd.DataFrame(array_smoke).to_csv(OUT / 'gse35643_receptor_array_values.csv', index=False)
print('Array annotation and all sample values (normalized log2-expression; no detection calls made by this analysis)')
print(pd.DataFrame(array_smoke).to_csv(index=False))

groups_a = {'Untreated_LL09':'U1','Untreated_LL05':'U2','Untreated_LL13':'U3','Untreated_LL01':'U4', 'Alb_LL07':'A1','Alb_LL03':'A2','Alb_LL11':'A3','Alb_LL15':'A4'}
for condition, columns, matrix, treatment in [
    ('GSE52778 untreated', [c for c in fpkm_a if c.startswith('Untreated_LL')], fpkm_a, 'untreated'),
    ('GSE52778 albuterol', [c for c in fpkm_a if c.startswith('Alb_LL')], fpkm_a, 'albuterol'),
    ('GSE58434 control untreated (study-level)', ['Control_Baseline_FPKM'], fpkm_b, 'control_untreated'),
    ('GSE58434 fatal asthma untreated (study-level)', ['Asthma_Baseline_FPKM'], fpkm_b, 'fatal_asthma_untreated'),
]:
    for gene in ['ADRB2', 'ADRB1', 'ADRB3', 'CHRM2', 'CHRM3', 'ACTA2', 'ACTG2', 'MYH11', 'TAGLN', 'PTPRC', 'EPCAM', 'PECAM1']:
        vals = matrix.loc[gene, columns].astype(float)
        summary.append({'series': condition, 'gene': gene, 'n_columns': len(columns),
                        'donor_ids': ';'.join(columns), 'FPKM': ';'.join(f'{x:.6g}' for x in vals),
                        'mean_FPKM': vals.mean(), 'median_FPKM': vals.median(), 'nonzero': int((vals > 0).sum())})
expr = pd.DataFrame(summary)
expr.to_csv(OUT / 'asm_expression_summary.csv', index=False)
print('\nExpression summary, beta receptors and controls')
print(expr[expr.gene.isin(['ADRB2','ADRB1','ADRB3','ACTA2','PTPRC'])].to_csv(index=False))

# Paired donors within this expression perturbation experiment (not bronchodilation).
v = fpkm_b[(fpkm_b.index.isin(['ADRB2', 'ADRB1']))][['Control_Baseline_FPKM','Asthma_Baseline_FPKM']]
print('Baseline study expression values\n', v)

# B. Salbutamol identity, measured activity, matched receptor contrasts.
ident = json.load(open(ROOT / 'data/raw/pubchem/albuterol_identity.json'))['PropertyTable']['Properties'][0]
print('\nCompound identity', ident)
allq = []
with open(ROOT / 'data/raw/pubchem/AID1963593.csv', newline='') as f:
    for row in csv.DictReader(f):
        if row['PUBCHEM_CID'] == '2083': allq.append(row)
print('qHTS fits; raw activities are normalized ratios (readout 665/615nm) with archive zero-point normalization applied, not manually normalized here; baseline FPKM summary columns are study-level estimates, not individual donors')
curves=[]
for row in allq:
    for rep in range(1, 4):
        for key, val in row.items():
            if key.startswith('Ratio-Activity at ') and key.endswith(f'Replicate_{rep}') and val:
                curves.append({'SID': row['PUBCHEM_SID'], 'replicate': rep,
                               'concentration_uM': float(key.split(' at ')[1].split(' uM')[0]), 'activity': float(val)})
        print(json.dumps({'SID':row['PUBCHEM_SID'],'replicate':rep,
                          'potency_uM': float(row[f'Potency-Replicate_{rep}']),
                          'efficacy_pct':float(row[f'Efficacy-Replicate_{rep}']),
                          'phenotype':row[f'Phenotype-Replicate_{rep}'],
                          'curve_description':row[f'Ratio-Curve_Description-Replicate_{rep}'],
                          'fit_r2':float(row[f'Ratio-Fit_R2-Replicate_{rep}'])},ensure_ascii=False))
pd.DataFrame(curves).to_csv(OUT/'salbutamol_qhts_points.csv',index=False)
potencies=[float(row[f'Potency-Replicate_{rep}']) for row in allq for rep in range(1,4)]
print('Potency arithmetic median, range:',np.median(potencies),min(potencies),max(potencies))
print('Potency geometric mean:',np.exp(np.mean(np.log(potencies))))

relations=[]
for aid in ['1760528','1760529','1798580']:
    j=json.load(open(ROOT / f'data/raw/pubchem/AID{aid}_concise.json'))
    c=j['Table']['Columns']['Column']
    for r in j['Table']['Row']:
        x=dict(zip(c,r['Cell']))
        if x['CID']=='2083' and x['Target GeneID'] in ['153','154']:
            relations.append(x)
print('\nFunctional receptor comparisons\n',pd.DataFrame(relations).to_csv(index=False))
a=next(x for x in relations if x['Target GeneID']=='153' and x['Activity Name']=='EC50')
b=next(x for x in relations if x['Target GeneID']=='154' and x['Activity Name']=='EC50')
print('ADRB1/ADRB2 functional EC50 ratio=',float(a['Activity Value [uM]'])/float(b['Activity Value [uM]']))
kd=lambda gene:next(x for x in relations if x['Target GeneID']==gene and x['Activity Name']=='Kd')
print('ADRB1/ADRB2 binding Kd ratio=',float(kd('153')['Activity Value [uM]'])/float(kd('154')['Activity Value [uM]']))
pd.DataFrame(relations).to_csv(OUT/'receptor_subtype_comparisons.csv',index=False)

rows = json.load(open(ROOT / 'data/raw/pubchem/cid2083_assaysummary.json'))
c=rows['Table']['Columns']['Column']; rr=[dict(zip(c,x['Cell'])) for x in rows['Table']['Row']]
tissue=[x for x in rr if x['AID'] in ['395059','426144','426234','1137784','481517','481519','640202'] and x['CID']=='2083' and x['Activity Value [uM]']]
print('\nTissue and independent functional assays\n',pd.DataFrame(tissue).to_csv(index=False))
pd.DataFrame(tissue).to_csv(OUT/'functional_and_tissue assays.csv',index=False)

# C. Clinical intervention data. No duplicate invented here: LS means and their posted mixed model analyses.
evaluate=[]
clinical = {}
for study in ['NCT03364608','NCT02584257','NCT05363670','NCT05300087']:
    j=json.load(open(ROOT / f'data/raw/{study}.json'))
    for m in j.get('resultsSection',{}).get('outcomeMeasuresModule',{}).get('outcomeMeasures',[]):
        if study=='NCT03364608' and m['title']=='Change From Baseline in FEV1 AUC0-6' or study!='NCT03364608' and m==j['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'][0]:
            n={x['groupId']:int(x['value']) for x in m['denoms'][0]['counts']}
            groups={x['id']:x['title'] for x in m['groups']}
            for cl in m.get('classes',[]):
                for cat in cl.get('categories',[]):
                    for x in cat['measurements']:
                        evaluate.append({'study':study,'endpoint':m['title'],'group':groups[x['groupId']], 'value':float(x['value']),
                                         'spread':x.get('spread'), 'lower':x.get('lowerLimit'), 'upper':x.get('upperLimit'), 'n':n[x['groupId']],
                                         'dispersion':m.get('dispersionType')})
            clinical[study]={'endpoint':m['title'],'unit':m.get('unitOfMeasure'),'analyses':m.get('analyses',[])}
            print('\nCLINICAL DESIGN',study, json.dumps(j['protocolSection']['designModule']))
            print('CLINICAL ENDPOINT',study,m['title'],m.get('unitOfMeasure'))
            print(pd.DataFrame([x for x in evaluate if x['study']==study]).to_csv(index=False))
            print('POSTED MODEL',json.dumps(m.get('analyses',[]),indent=2))
pd.DataFrame(evaluate).to_csv(OUT/'clinical_intervention_values.csv',index=False)
with open(OUT/'clinical_analyses.json','w') as f:json.dump(clinical,f,indent=2)
dfev1=pd.DataFrame([x for x in evaluate if x['study']=='NCT03364608']).set_index('group')
print('FEV1 AUC contrasts (drug minus placebo):')
for group,row in dfev1.iterrows():
    if group=='Placebo MDI':continue
    diff=row.value-dfev1.loc['Placebo MDI','value']
    # independent approximation only; crossover paired analysis is retained above.
    se=(float(row.upper)-float(row.lower))/(2*stats.t.ppf(.975,int(row.n)-1))
    sep=(float(dfev1.loc['Placebo MDI','upper'])-float(dfev1.loc['Placebo MDI','lower']))/(2*stats.t.ppf(.975,int(dfev1.loc['Placebo MDI','n'])-1))
    approx_se=np.sqrt(se**2+sep**2)
    df=(se**2+sep**2)**2/(se**4/(int(row.n)-1)+sep**4/(int(dfev1.loc['Placebo MDI','n'])-1))
    print(group, 'difference',diff,'independent-arm approx 95% CI', (diff-stats.t.ppf(.975,df)*approx_se,diff+stats.t.ppf(.975,df)*approx_se), 'NOT used as paired crossover inference')

mc=clinical['NCT02584257']['analyses']
print('Methacholine fold protection, 2**posted log2 contrast and CI')
for an in mc:
    if an.get('paramValue'):
        print(an['groupIds'], 'contrast',an['paramValue'],'CI',an['ciLowerLimit'],an['ciUpperLimit'],
              'fold',2**float(an['paramValue']),'foldCI',2**float(an['ciLowerLimit']),2**float(an['ciUpperLimit']),'p',an.get('pValue'))

j=json.load(open(ROOT / 'data/raw/NCT05300087.json'))
for m in j['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']:
    if m['title']=='Cmax':
        for x in m['classes'][0]['categories'][0]['measurements']:
            group={g['id']:g['title'] for g in m['groups']}[x['groupId']]
            print('PK', group, 'Cmax pg/mL', x['value'], 'Cmax nM at molecular weight 239.31 g/mol',float(x['value'])/239.31)

# D. Raw laser-capture depth check; row counts are already generated from files in the tar.
raw=[]
with tarfile.open(ROOT / 'data/raw/geo/GSE38003_RAW.tar') as tar:
    for member in tar.getmembers():
        lines=gzip.decompress(tar.extractfile(member).read()).decode().splitlines()
        start=next(i for i,x in enumerate(lines) if x.startswith('Gene  Name'))
        counts={};total=0
        for x in csv.DictReader(lines[start:]):
            n=int(x['Num Unique  Matching Reads']);total+=n
            if x['Gene  Name'] in ['ADRB2','ADRB1','MYH11','CALD1','CHRM3']:
                counts[x['Gene  Name']]=n
        raw.append({'sample':member.name,'total_unique_matching_reads':total,**counts})
print('\nGSE38003 raw total and genes')
print(pd.DataFrame(raw).to_csv(index=False))
print('ADRB2',sum(x.get('ADRB2',0) for x in raw),'reads in',sum(x.get('ADRB2',0)>0 for x in raw),'of',len(raw),'samples; total unique matching reads',sum(x['total_unique_matching_reads'] for x in raw))
print('ADRB1',sum(x.get('ADRB1',0) for x in raw),'reads in',sum(x.get('ADRB1',0)>0 for x in raw),'of',len(raw),'samples')
print('MYH11 median counts',np.median([x.get('MYH11',0) for x in raw]))
