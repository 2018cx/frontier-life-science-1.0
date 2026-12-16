#!/usr/bin/env python3
"""Collate the final quantitative claims from saved analysis outputs into report_assets.json."""
import json,csv,collections,statistics,gzip,re
OUT='/app/analysis/outputs/'
Lj=list(csv.DictReader(open(OUT+'ligand_specificity.csv')))
Lp=[r for r in Lj if not (r['pdb']=='8T5W' and r['lig_resseq']=='304')]
C=list(csv.DictReader(open(OUT+'ligand_contacts_all.csv')))
rob=json.load(open('/app/analysis/data/robust_conservation_full.json'))
align=json.load(open('/app/analysis/data/aligned_conservation.json'))
# structural contact union/summary
summary={
 'pdb_primary_ligand_instances':len(Lp),
 'contact_residues_4p0_median':statistics.median(int(r['n_res_4p0']) for r in Lp),
 'contact_residues_4p5_median':statistics.median(int(r['n_res_4p5']) for r in Lp),
 'lig_atoms_within_4p5_median':statistics.median(int(r['n_lig_atoms_with_protein_within_4p5']) for r in Lp),
 'raw_sequence_counts':{'A_unique_full':1381,'B_unique_full':48,'A_H1N1_unique_full':204,'A_H3N2_unique_full':199,'A_other_unique_full':986,
 'A_records_full':1763,'B_records_full':50,'A_reviewed_full':93,'B_reviewed_full':5},
 'robust_A_sites':{str(p):rob['A'][str(p)] for p in [36,38,41,80,108,119,120,121,134]},
 'robust_B_sites':{str(p):rob['B'][str(p)] for p in [38,41,81,109,120,121,122,135]},
}
json.dump(summary,open(OUT+'report_assets.json','w'),indent=2)
print(json.dumps(summary,indent=2)[:4000])
