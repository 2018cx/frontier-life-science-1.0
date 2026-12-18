#!/usr/bin/env python3
from pathlib import Path
import json, pandas as pd, numpy as np, gemmi
ROOT=Path('/app');out=ROOT/'analysis/tables';out.mkdir(exist_ok=True)
def assay_value(aid):
 rows=pd.read_csv(out/'mitapivat_selected_biochemical_measurements.csv')
 return float(rows.loc[rows.AID==aid,'value_uM'].iloc[0])*1000
def structure_record(pid,isoform,contact_file):
 import gemmi
 st=gemmi.read_structure(str(ROOT/f'data/raw/rcsb/{pid}.cif.gz'))
 d=pd.read_csv(out/contact_file)
 fbp=sum(r.name=='FBP' for c in st[0] for r in c)
 copies=d.groupby(['ligand_chain','ligand_number'])
 return {'isoform':isoform,'WV2_copies':len(copies),'FBP_copies':fbp,'structural_method':st.info['_exptl.method'],'resolution_A':st.resolution,
         'contact_residues_per_copy':copies.position.nunique().tolist(), 'minimum_contact_A_per_copy':copies.minimum_distance_A.min().tolist(),
         'two_subunit_sites_all_copies':bool((copies.protein_chain.nunique()==2).all())}
summary={}
join=pd.read_csv(out/'clinvar_gnomad_PKLR_exact_GRCh38_join.tsv',sep='\t')
profile=join.groupby('group').agg(variants=('VariationID','count'),observed=('AC',lambda x:int((x>0).sum())),median_AF=('AF','median'),max_AF=('AF','max'),sum_homozygotes=('homozygotes','sum'))
profile.to_csv(out/'variant_classification_frequency_summary.csv')
print(profile)
summary['clinvar']=json.loads((ROOT/'analysis/logs/clinvar_analysis.json').read_text())
summary['clinvar']['frequency_profile']=profile.to_dict(orient='index')
summary['clinvar']['pathogenic_likely_pathogenic_total']=summary['clinvar']['groups']['P_LP']
summary['clinvar']['P_LP_exact_joins']=len(join[join.group=='P_LP'])
for variant in ['p.Arg486Trp','p.Arg510Gln','p.Asp331Glu','p.Glu241Ter']:
 s=join[join.Name.str.contains(variant,regex=False)]
 print('KEY',variant,s[['Name','Class','AF','homozygotes','AC','AN']].to_dict('records'))
g=json.loads((ROOT/'data/raw/gnomad/PKLR_gnomad_r4.json').read_text())['data']['gene']
summary['gnomad_v4']={'variants':len(g['variants']),'constraint':g['gnomad_constraint']}
expression=pd.read_csv(out/'GSE53635_PKLR_current_isoform_aggregate.csv')
stages=['ProE','Early_basophilic','Late_basophilic','Polychromatic','Orthochromatic']
stage_medians=expression.groupby('stage').fpkm.median().reindex(stages)
wide=expression.pivot(index='batch',columns='stage',values='fpkm')
ratios=(wide['Orthochromatic']/wide['ProE']).tolist()
summary['expression']={
 'dataset':'GSE53635','n':len(expression),'donors':expression.batch.nunique(),
 'R_specific_transcript':'ENST00000342741',
 'FPKM_stage_donor_medians':stage_medians.to_dict(),
 'counts_totals_of_current_transcripts':'three current annotated transcript IDs aggregated; donor FPKM median',
 'ortho_to_proe_median_ratio':float(stage_medians['Orthochromatic']/stage_medians['ProE']),
 'ortho_to_proe_exact_donor_ratios':ratios
}
pept=pd.read_csv(out/'erythrocyte_proteome_PKLR_peptides_isoform_verification.csv')
groups=pd.read_csv(out/'erythrocyte_proteome_selected_proteinGroups.csv')
pklr=groups.loc[groups['Gene names']=='PKLR'].iloc[0]
summary['mature_RBC_proteomics']={'dataset':'PXD002339','protein_group_id':608,'unique_peptides':int(pklr['Unique peptides']),'razor_unique':int(pklr['Razor + unique peptides']),'sequence_coverage_percent':float(pklr['Sequence coverage [%]']),'pep':float(pklr.PEP),'peptides_with_PEP_below_0.01':int((pd.read_csv(out/'erythrocyte_proteome_PKLR_peptides.csv').PEP<0.01).sum()),
 'R_specific_peptides':pept.loc[~pept.in_L_isoform&~pept.in_PKM,['Sequence','PEP','Score','N_terminal_R_signature']].to_dict(orient='records')}
identity=pd.read_csv(out/'chemical_identity.csv')
assert identity.InChIKey.nunique()==1
summary['drug_identity']={'CID':59634741,'PDB_ligand':'WV2','InChIKey':identity.InChIKey.iloc[0],'heavy_atoms':int(identity.heavy_atoms.iloc[0]),'molecular_formula':identity.formula.iloc[0]}
pdb={'9WDO':structure_record('9WDO','full-length PK-R','9WDO_WV2_PKR_contacts_verified.csv'),
     '9WDQ':structure_record('9WDQ','full-length PK-R','9WDQ_WV2_PKR_contacts_verified.csv'),
     '9WDT':structure_record('9WDT','full-length PK-R','9WDT_WV2_PKR_contacts_verified.csv'),
     '8XFD':structure_record('8XFD','PK-L, not full-length PK-R','8XFD_WV2_PKL_contacts_verified.csv')}
pdb['8XFD']['ligand_position_coordinate_mapping']='author + 2 = PK-L; author + 33 = PK-R equivalent'
pdb['8XFD']['minimum_WV2_FBP_distance_A']=float(pd.read_csv(out/'8XFD_drug_FBP_distances.csv').minimum_atom_distance_A.min())
summary['drug_evidence']={'direct_ATP_production_apparent_EC50_nM':assay_value(2061040),'paired_ATP_production_PKM2_EC50_nM':assay_value(2061039),'relative_PKLR_vs_PKM2_paired':assay_value(2061039)/assay_value(2061040),'PDB_deposited_models':pdb,'PKLR_separate_AC50_nM':assay_value(1696504),'separate_PKM2_activation_nM':assay_value(1881889)}
summary['controls']={'isoform_verification':'Two exact R-isoform-discriminating peptides support the erythrocyte assignment; 8XFD is explicitly a PK-L binding control, not PK-R replication','activator_substrate_caveat':'Kinase-Glo quantifies ATP production from PK reaction but source reports ADP dose twice and no independent raw curve; see assay record limitation'}
print(json.dumps(summary,indent=2))
(out/'summary_quantitative_results.json').write_text(json.dumps(summary,indent=2))
