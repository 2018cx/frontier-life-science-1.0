#!/usr/bin/env python3
"""Collect key executed metrics used in the report."""
import json,re,pandas as pd,numpy as np
R='/app/analysis/results'; W='/app/analysis/raw'
out={}
cv=pd.read_csv(f'{R}/clinvar_gla_classified.tsv',sep='\t')
pl=cv[cv.is_mane_small&cv.is_PLP&cv.criteria_provided]
pos=set()
for e in pl.p_expr.dropna(): pos.update(int(z) for aa,z in re.findall(r'([A-Z][a-z]{2})(\d+)',e) if aa!='Ter')
out['clinvar']={
 'all_gla_records':len(cv),'mane_small_records':int(cv.is_mane_small.sum()),
 'plp_criteria_records':len(pl),'plp_fabry_records':int(pl.fabry_trait.sum()),'plp_fabry_fraction':float(pl.fabry_trait.mean()),
 'plp_multi_submitter_records':int(pl.review_status.eq('criteria provided, multiple submitters, no conflicts').sum()),
 'plp_multi_submitter_fabry':int(pl[pl.review_status.eq('criteria provided, multiple submitters, no conflicts')].fabry_trait.sum()),
 'plp_unique_aa_positions':len(pos),'plp_classes':pl.variant_class.value_counts().to_dict(),
 'conservative_lof_records':int(pl.variant_class.isin(['frameshift','stop_gained','splice_site','start_lost']).sum()),
 'conservative_lof_fraction':float(pl.variant_class.isin(['frameshift','stop_gained','splice_site','start_lost']).mean())}
g=json.load(open(f'{W}/gnomad_gla_constraint.json'))['data']['gene']['gnomad_constraint']
out['gnomad_constraint']=g
sets=pd.read_csv(f'{R}/variant_structure_set_summary.tsv',sep='\t')
tests=pd.read_csv(f'{R}/variant_structure_tests.tsv',sep='\t')
perm=pd.read_csv(f'{R}/variant_spatial_clustering_permutation.tsv',sep='\t')
out['structure_enrichment']={'sets':sets.to_dict('records'),'tests':tests.to_dict('records'),'permutation':perm.to_dict('records')}
pocket=pd.read_csv(f'{R}/pathogenic_variants_at_migalastat_pocket.tsv',sep='\t')
out['pocket_pathogenic']={'records':len(pocket),'residues':int(pocket.position.nunique()),'missense_records':int((pocket.variant_class=='missense').sum()),
 'multi_submitter_records':int(pocket.review_status.eq('criteria provided, multiple submitters, no conflicts').sum())}
ov=pd.read_csv(f'{R}/clinvar_gnomad_exact_hgvsc_overlap.tsv',sep='\t'); x=ov[ov.is_PLP]
plof={'frameshift_variant','stop_gained','splice_acceptor_variant','splice_donor_variant'}; y=x[x.consequence.isin(plof)&(x.exome_ac.fillna(0)>0)]
out['clinvar_gnomad_overlap']={'plp_exact_hgvsc':len(x),'multi_submitter':int(x.review_status.eq('criteria provided, multiple submitters, no conflicts').sum()),
 'max_exome_af':float(x.exome_af.max()),'hemizygotes':int(x.exome_hemi.fillna(0).sum()),'plof_ac_gt0':len(y),'plof_total_ac':float(y.exome_ac.sum()),'plof_hemizygotes':int(y.exome_hemi.fillna(0).sum())}
out['chemical_identity']=json.load(open(f'{R}/chemical_identity_comparison.json'))
out['ligand_validation']=pd.read_csv(f'{R}/DGJ_ligand_validation.tsv',sep='\t').to_dict('records')
out['contact_consensus']=pd.read_csv(f'{R}/migalastat_contact_consensus.tsv',sep='\t').to_dict('records')
out['polar_consensus']=pd.read_csv(f'{R}/migalastat_polar_interaction_consensus.tsv',sep='\t').to_dict('records')
out['pose']=pd.read_csv(f'{R}/migalastat_pose_reproducibility.tsv',sep='\t').to_dict('records')
out['conformation']=pd.read_csv(f'{R}/conformation_comparisons.tsv',sep='\t').to_dict('records')
out['dimer']=pd.read_csv(f'{R}/dimer_conformation_comparisons.tsv',sep='\t').to_dict('records')
out['offtarget_catalytic']=pd.read_csv(f'{R}/offtarget_DGJ_catalytic_distance_summary.tsv',sep='\t').to_dict('records')
out['qhts_fits']=pd.read_csv(f'{R}/pubchem_qhts_migalastat_fits.tsv',sep='\t').to_dict('records')
json.dump(out,open(f'{R}/key_metrics.json','w'),indent=1,default=lambda o:o.item() if hasattr(o,'item') else str(o))
print(json.dumps(out['clinvar'],indent=1));print('\nconstraint',out['gnomad_constraint']);print('\noverlap',out['clinvar_gnomad_overlap']);print('\npocket',out['pocket_pathogenic'])
