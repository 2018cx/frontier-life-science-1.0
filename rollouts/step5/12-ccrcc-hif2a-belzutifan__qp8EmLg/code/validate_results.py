from pathlib import Path
import json,csv,math
from openpyxl import load_workbook
root=Path('/app/analysis')
s=json.loads((root/'structures/structural_summary.json').read_text())
assert s['7W80']['ligand']=='72Q' and s['7W80']['contact_residues']==22
assert s['7W80']['ligand_partner_pairs_le_4A']==0 and s['5TBM']['ligand_partner_pairs_le_4A']==0
assert s['5TBM']['ligand']=='79A' and s['5TBM']['contact_residues']==21
assert s['7W80_contact_pocket']['identical']==s['7W80_contact_pocket']['total']==22
assert s['PASB_alignment']['identical']==70 and s['PASB_alignment']['aligned_pairs']==71
with (root/'structures/structural_contacts.tsv').open() as h:
    contacts=list(csv.DictReader(h,delimiter='\t'))
set_7={int(r['human_residue']) for r in contacts if r['pdb']=='7W80'}
set_5={int(r['human_residue']) for r in contacts if r['pdb']=='5TBM'}
assert len(set_7)==22 and len(set_5)==21 and len(set_7 & set_5)==21
assert not s['ligands']['comparison']['same_InChIKey']
assert math.isclose(s['ligands']['comparison']['Morgan_r2_Tanimoto'],0.6290322580645161)
with (root/'selected_contrasts.tsv').open() as h:
    rows=list(csv.DictReader(h,delimiter='\t'))
rescue=[float(r['ratio_of_means']) for r in rows if r['panel']=='Figure 1L' and r['contrast'].startswith('HIF2A WT / EV')]
assert len(rescue)==4 and min(rescue)>1.79 and max(rescue)<2.15
ctrl=next(r for r in rows if r['panel']=='Figure 1L' and r['contrast']=='HIF2A WT sgCtrl / EV sgCtrl')
assert math.isclose(float(ctrl['ratio_of_means']),1.0133333333333334)
ndrg1=next(r for r in rows if r['panel']=='Fig S2B' and r['context']=='Hypoxia NDRG1' and r['contrast'].startswith('Belzutifan'))
assert 0.135 < float(ndrg1['ratio_of_means']) < 0.136
wb=load_workbook(root/'workbook_A.xlsx',data_only=True)
strings=[str(c.value) for ws in wb.worksheets for row in ws.iter_rows() for c in row if c.value is not None]
assert not any(('HIF' in x and ('KO' in x or 'knock' in x.lower() or 'siRNA' in x)) for x in strings)
print('PASS: structural identities, contact counts, pocket conservation, ligand mismatch, rescue effects, and T-cell PD effect reproduce.')
