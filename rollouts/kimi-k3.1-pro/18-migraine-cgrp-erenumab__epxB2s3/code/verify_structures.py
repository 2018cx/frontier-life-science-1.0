"""Independent audit of coordinate provenance and selected structural claims."""
import csv,json,math
from pathlib import Path
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
ROOT=Path('/app'); S=ROOT/'data/raw/structures'; T=ROOT/'analysis/tables'
def read(f):
 with open(f) as h:return list(csv.DictReader(h,delimiter='\t'))
for pdb in ['6UMG','7KNU']:
 x=MMCIF2Dict(S/(pdb+'.cif'))
 print(pdb,'method',x.get('_exptl.method'),'title',x.get('_struct.title'))
 print('entities',list(zip(x['_entity.id'],x['_entity.pdbx_description'])))
 print('peptide sequence',[v.replace('\n','') for v in x['_entity_poly.pdbx_seq_one_letter_code_can'] if 'ACDTATCVTHRLAGLLSRSGGVVKNNFVPTNVGSKAF' in v])
 print('resolution',x.get('_refine.ls_d_res_high') or x.get('_em_3d_reconstruction.resolution'))
seq=json.load(open(T/'structure_results.json'))['antibody_length_and_identity']
print('Fab sequence identity',seq)
r=json.load(open(T/'structure_results.json'))
for copy in ['complex1','complex2']:
 print(copy,r[copy+'_BSA_A2'],r[copy]['contacts_by_chain'])
 clean=[]
 for row in r[copy]['contact_table']:
  n=int(''.join(c for c in row['receptor_residue'] if c.isdigit()))
  if row['receptor_chain'].upper()=='C' and n>=23 or row['receptor_chain'].upper()=='R':clean.append(row)
 print(copy,'native contact table count',len(clean),'CALCRL',sum(row['receptor_chain'].upper()=='C' for row in clean),'RAMP1',sum(row['receptor_chain'].upper()=='R' for row in clean))
other=[row['receptor_residue'] for row in r['complex1']['contact_table'] if row['receptor_chain']=='C' and (row['receptor_residue'].startswith('GLU29') or row['receptor_residue'].startswith('THR131'))]
a2={row['receptor_residue'] for row in r['complex2']['contact_table'] if row['receptor_chain']=='c'}
a1={row['receptor_residue'] for row in r['complex1']['contact_table'] if row['receptor_chain']=='C'}
print('native CALCRL shared between copies',sorted(a1&a2),'only first copy',sorted(a1-a2),'only second',sorted(a2-a1))
print('tag-related residues in complex1',other)
print("Numbering limits: receptor C/c mmCIF entity indices are construct numbering; native CALCRL 23/29/131 corresponds to PDB 17/23/125. 23 shared C/c contacts exclude five first-copy-only C contacts and tag-contact differences are not automatically called native-calibrated.")
print('7KNU Phe37 direct receptor contacts')
for row in r['Phe37_native_receptor_contacts']:print(row)
print('displacement study, not a simultaneous binding assay',r['PDB7KNU_ECD_alignment'],r['PDB3N7P_ECD_alignment'])
print('STRUCTURE AUDIT COMPLETE')
