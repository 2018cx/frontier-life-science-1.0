"""Collect the executed analysis outputs into one auditable JSON file."""
import json, pandas as pd, numpy as np, os, re
D='/app/data'
out={}
# ClinVar
u=pd.read_csv(D+'/clinvar_MYH7_unique.tsv',sep='\t',low_memory=False)
pat=re.compile(r'p\.\(?([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|Ter|=)'); ex=u.Name.str.extract(pat); u['ppos']=pd.to_numeric(ex[1],errors='coerce'); u['pchange']=ex[0].fillna('')+ex[1].fillna('')+ex[2].fillna(''); u.loc[u.pchange=='','pchange']=None
u['hcm']=u.PhenotypeList.fillna('').str.contains('hypertrophic cardiomyopathy',case=False,regex=False); u['plp']=u.ClinicalSignificance.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic']); u['high']=u.ReviewStatus.isin(['reviewed by expert panel','criteria provided, multiple submitters, no conflicts'])
x=u[u.hcm&u.plp]
out['clinvar_sensitivity']={'hcm_plp_excluding_any_dilated_term':int((x.PhenotypeList.fillna('').str.contains('hypertrophic cardiomyopathy',case=False)&~x.PhenotypeList.fillna('').str.contains('dilated cardiomyopathy',case=False)).sum()),'hcm_plp_exact_phenotype_string':int(x.PhenotypeList.fillna('').str.fullmatch('Hypertrophic cardiomyopathy').sum())}
out['clinvar']={'unique_variation_ids':int(len(u)),'hcm_annotated':int(u.hcm.sum()),'plp_all':int(u.plp.sum()),'hcm_plp':int((u.hcm&u.plp).sum()),'hcm_plp_high_confidence':int((u.hcm&u.plp&u.high).sum()),'hcm_plp_review_counts':u.loc[u.hcm&u.plp,'ReviewStatus'].value_counts().to_dict(),'hcm_plp_type_counts':u.loc[u.hcm&u.plp,'Type'].value_counts().to_dict(),'hcm_plp_protein_position_n':int((u.hcm&u.plp&u.ppos.notna()).sum())}
# domain
out['clinvar_domain']=pd.read_csv(D+'/clinvar_domain_distribution.tsv',sep='\t').to_dict('records')
from scipy.stats import fisher_exact, binomtest
h=u[u.hcm & u.ppos.notna()].copy(); h['motor']=h.ppos.between(85,778)
a=int((h.plp & h.motor).sum()); b=int((h.plp & ~h.motor).sum()); c=int((~h.plp & h.motor).sum()); d=int((~h.plp & ~h.motor).sum())
odds,p=fisher_exact([[a,b],[c,d]])
hc=u[u.hcm & u.plp & u.high & u.ppos.notna()].copy(); hc['motor']=hc.ppos.between(85,778)
out['clinvar_high_confidence_domain']={'n':int(len(hc)),'motor':int(hc.motor.sum()),'motor_fraction':float(hc.motor.mean())}
out['clinvar_domain_enrichment']={'hcm_parsed':int(len(h)),'table_plp_motor_nonmotor_nonplp_motor_nonmotor':[[a,b],[c,d]],'odds_ratio':float(odds),'fisher_p':float(p),'plp_motor_fraction':a/(a+b),'nonplp_motor_fraction':c/(c+d)}
contact=[164,167,168,666,710,711,712,713,721,722,770,774]
hh=u[u.hcm & u.plp & u.ppos.notna()]; k=int(hh.ppos.isin(contact).sum()); n=int(len(hh)); m=len(contact); L=1935
odds2,p2=fisher_exact([[k,n-k],[m-k,L-m-(n-k)]],alternative='greater')
out['clinvar_pocket_enrichment']={'n_hcm_plp_with_position':n,'n_at_contact_positions':k,'contact_positions':contact,'expected':n*m/L,'fold':(k/n)/(m/L),'odds_ratio':float(odds2),'fisher_p':float(p2),'binomial_p':float(binomtest(k,n,m/L,alternative='greater').pvalue)}
# constraint
out['gnomad_constraint']=json.load(open(D+'/gnomad_MYH7_constraint.json'))
# GTEx
out['gtex']=json.load(open(D+'/gtex_MYH7_summary.json'))
# GEO
for acc in ['GSE249925','GSE180313','GSE206978']:
 s=json.load(open(D+'/'+acc+'_summary.json')); out[acc]={k:s[k] for k in ['n_genes_input','n_genes_tested','n_HCM','n_control','MYH7'] if k in s}
out['GSE249925_sensitivity']=json.load(open(D+'/GSE249925_MYH7_sensitivity.json'))
out['mavacamten_perturbation']=json.load(open(D+'/GSE326720_mavacamten_perturbation.json'))
out['biostudies_human_atrial_function']=json.load(open(D+'/biostudies_human_atrial_function.json'))
# ligand
out['ligand_identity']=json.load(open(D+'/ligand_identity.json'))
ass=pd.read_csv(D+'/pubchem_mavacamten_assay_inventory.tsv',sep='\t')
out['pubchem_assay_inventory']={'n_records':int(len(ass)),'n_chembl_source':int((ass.source_name=='ChEMBL').sum()),'n_non_chembl':int((ass.source_name!='ChEMBL').sum()),'myosin_named_non_chembl':int(((ass.source_name!='ChEMBL') & ass.name.fillna('').str.contains('myosin',case=False)).sum()),'myosin_named_chembl':int(((ass.source_name=='ChEMBL') & ass.name.fillna('').str.contains('myosin',case=False)).sum())}
# structures
out['structure_sequence_identity']=pd.read_csv(D+'/structure_sequence_identity.tsv',sep='\t').to_dict('records')
out['structure_ligand_summary']=pd.read_csv(D+'/structure_ligand_summary.tsv',sep='\t').to_dict('records')
out['structure_comparison']=pd.read_csv(D+'/structure_comparison.tsv',sep='\t').to_dict('records')
out['ihm_metrics']=pd.read_csv(D+'/ihm_interhead_metrics.tsv',sep='\t').to_dict('records')
out['pocket_region_distances']=pd.read_csv(D+'/pocket_region_distances.tsv',sep='\t').to_dict('records')
out['pocket_conservation']=pd.read_csv(D+'/pocket_conservation.tsv',sep='\t').to_dict('records')
out['gnomad_pocket']=json.load(open(D+'/gnomad_pocket_variant_summary.json'))
# contact frequencies human
c=pd.read_csv(D+'/structure_ligand_protein_contacts.tsv',sep='\t'); h=c[c.entry.str.startswith('9')]
freq=h[h.min_distance_A<=4].groupby(['protein_resname','protein_resseq']).size().sort_values(ascending=False)
out['human_contact_frequency_within_4A']=[{'residue':f'{a}{int(b)}','n_copies':int(v)} for (a,b),v in freq.items()]
json.dump(out,open(D+'/key_results.json','w'),indent=2,default=lambda o: None if (isinstance(o,float) and np.isnan(o)) else str(o))
print('wrote',D+'/key_results.json',os.path.getsize(D+'/key_results.json'))
