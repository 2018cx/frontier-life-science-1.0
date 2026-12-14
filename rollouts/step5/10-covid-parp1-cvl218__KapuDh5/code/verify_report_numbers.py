import json
from pathlib import Path
import pandas as pd

ROOT = Path('analysis/results')
PRIMARY = ['parp1_machinery','parthanatos_associated','regulated_cell_death','antiviral_interferon','inflammation','ifn_gamma']

def show(title, frame):
    print(f'\n## {title}')
    print(frame.to_string(index=False))

print('# Verification of quantitative report claims')
for name in ['lethal_lung','pbmc_severity','infection_lung']:
    d=json.loads((Path('analysis/intermediate')/name/'extraction_summary.json').read_text())
    print('\nDATASET',name)
    for key in ['dataset_id','dataset_version_id','sha256','n_cells','n_genes','group_columns','n_pseudobulk_groups','selected_genes_missing']:
        print(f'{key}={d[key]}')
    meta=pd.read_csv(Path('analysis/intermediate')/name/'pseudobulk_metadata.csv')
    if name=='infection_lung':
        cells=pd.read_csv(Path('analysis/intermediate')/name/'cell_metadata.csv.gz',keep_default_na=False)
        print('donors='+str(cells['donor_id'].nunique()))
        print('cells_by_virus_strain='+str(cells['virus_strain'].value_counts().to_dict()))
    elif 'disease' in meta and 'donor_id' in meta:
        print('donors_by_disease='+str(meta.groupby('disease')['donor_id'].nunique().to_dict()))
    elif 'donor_id' in meta:
        print('donors='+str(meta['donor_id'].nunique()))

lm=pd.read_csv(ROOT/'lethal_module_effects.csv')
ln=pd.read_csv(ROOT/'lethal_module_expression_matched_null.csv')
merged=lm.merge(ln[['cell_type','feature','q_expression_matched_null']],on=['cell_type','feature'],how='left')
sel=merged[(merged.q_permutation<0.05)&(merged.feature.isin(PRIMARY))]
show('Lethal COVID vs normal primary modules q<0.05',sel[['cell_type','feature','mean_difference_a_minus_b','bootstrap_95ci_low','bootstrap_95ci_high','q_permutation','q_expression_matched_null']].sort_values(['feature','cell_type']))
show('Expression-matched-null q<0.05',ln[ln.q_expression_matched_null<0.05][['cell_type','feature','observed_mean_difference','q_expression_matched_null']])
lg=pd.read_csv(ROOT/'lethal_gene_effects.csv')
show('Lethal PARP1 mRNA by cell type',lg[lg.feature=='PARP1'][['cell_type','mean_difference_a_minus_b','bootstrap_95ci_low','bootstrap_95ci_high','q_permutation']].sort_values('q_permutation'))
show('Lethal selected gene effects q<0.05',lg[(lg.q_permutation<0.05)&(lg.feature.isin(['PARP1','AIFM1','MIF','FEN1','APEX1','BAX','CASP3','RIPK1','RIPK3','MLKL','ISG15','MX1','OAS1','IFIT1','IRF7','TNF','IL6','IL1B','CXCL10','NLRP3','IFNG']))][['cell_type','feature','mean_difference_a_minus_b','q_permutation']].sort_values(['feature','cell_type']))
lpn=pd.read_csv(ROOT/'lethal_parthanatos_nonparp1.csv').merge(pd.read_csv(ROOT/'lethal_parthanatos_nonparp1_null.csv')[['cell_type','feature','q_expression_matched_null']],on=['cell_type','feature'],how='left')
show('Non-PARP1 parthanatos genes q<0.05',lpn[lpn.q_permutation<0.05][['cell_type','mean_difference_a_minus_b','bootstrap_95ci_low','bootstrap_95ci_high','q_permutation','q_expression_matched_null']])
ps=pd.read_csv(ROOT/'pbmc_severity_module_correlations.csv')
print('\nPBMC module tests=',len(ps),' q<0.05=',int((ps.q_permutation<0.05).sum()))
show('PBMC primary-module minimum q',ps[ps.feature.isin(PRIMARY)].sort_values('q_permutation').head(5)[['cell_type','feature','n_donors','spearman_rho','p_permutation','q_permutation']])
s=pd.read_csv(ROOT/'lethal_onset_to_death_correlations.csv')
print('\nLethal onset-to-death primary-module minimum q=',s[s.feature.isin(PRIMARY)].q_permutation.min())
show('Lethal onset-to-death primary-module minimum rows',s[s.feature.isin(PRIMARY)].sort_values('q_permutation').head(5)[['cell_type','feature','n_donors','spearman_rho','p_permutation','q_permutation']])
i=pd.read_csv(ROOT/'infection_module_effects.csv')
rows=[]
for feature in PRIMARY:
    x=i[i.feature==feature].wa1_minus_mock
    rows.append({'feature':feature,'n_cell_types':len(x),'positive':int((x>0).sum()),'negative':int((x<0).sum()),'median_effect':x.median(),'min_effect':x.min(),'max_effect':x.max()})
show('WA1 vs Mock descriptive module effects',pd.DataFrame(rows))
v=pd.read_csv(ROOT/'infection_viral_load_correlations.csv')
rows=[]
for feature in PRIMARY:
    x=v[v.feature==feature].spearman_rho_log1p_viral_umis
    rows.append({'feature':feature,'n_cell_types':len(x),'median_rho':x.median(),'min_rho':x.min(),'max_rho':x.max()})
show('WA1 viral-load descriptive correlations',pd.DataFrame(rows))
c=pd.read_csv(ROOT/'lethal_parp1_coexpression.csv')
show('PARP1 vs non-PARP1 parthanatos donor coexpression',c[(c.analysis=='lethal_covid_donor_level')&(c.feature=='parthanatos_associated')][['cell_type','n_donors','spearman_rho_PARP1_vs_module']])

show('Docking summary',pd.DataFrame(json.loads((ROOT/'docking_summary.json').read_text())).T.reset_index().rename(columns={'index':'key'}))
hb=pd.read_csv(ROOT/'docking_hbond_candidates.csv')
show('Top docking polar-contact candidates',hb[hb.ligand.str.startswith('cvl218')].sort_values('distance_A').groupby(['structure','ligand']).head(4)[['structure','ligand','residue','protein_atom','ligand_element','distance_A']])
print('\nIDENTITY',json.dumps(json.loads((ROOT/'cvl218_ligand_identity_check.json').read_text()),sort_keys=True))
print('\nPREPARATION',json.dumps(json.loads(Path('analysis/docking/preparation_summary.json').read_text()),sort_keys=True))
trial=json.loads(Path('data/clinicaltrials_cvl218.json').read_text())['studies'][0]['protocolSection']
print('\nCLINICAL',json.dumps({'nctId':trial['identificationModule']['nctId'],'phase':trial.get('designModule',{}).get('phases'),'status':trial['statusModule']['overallStatus'],'lastKnownStatus':trial['statusModule']['lastKnownStatus'],'statusVerifiedDate':trial['statusModule']['statusVerifiedDate'],'enrollment':trial.get('designModule',{}).get('enrollmentInfo')},sort_keys=True))
