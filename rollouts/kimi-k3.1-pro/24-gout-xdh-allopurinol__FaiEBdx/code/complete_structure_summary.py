import json,numpy as np
from Bio.PDB import MMCIFParser
from Bio.Align import PairwiseAligner,substitution_matrices
from Bio.Seq import Seq
from pathlib import Path
lig=json.load(open('/app/data/raw/rcsb_chemcomp_141.json'));pc=json.load(open('/app/data/raw/pubchem_oxypurinol_properties.json'))['PropertyTable']['Properties'][0]
human=Seq(json.load(open('/app/data/raw/uniprot_P47989.json'))['sequence']['value'])
bovine=Seq(''.join(l for l in Path('/app/data/raw/uniprot_P80457_COW.fasta').read_text().splitlines() if not l.startswith('>')))
a=PairwiseAligner();a.mode='global';a.open_gap_score=-5;a.extend_gap_score=-.5;a.substitution_matrix=substitution_matrices.load('BLOSUM62');ali=a.align(bovine,human)[0]
mapping={}
for (s,e),(h,t) in zip(*ali.aligned):
 for i in range(e-s):mapping[s+i+1]=h+i+1
print('Sequence lengths bovine/human',len(bovine),len(human),'score',ali.score)
for r in [802,880,914,1009,1010,1079]:print('mapped residue',r,mapping[r],bovine[r-1],human[mapping[r]-1])
for pdb in ['3bdj','8j79']:
 s=MMCIFParser(QUIET=True).get_structure(pdb,'/app/data/raw/'+pdb+'.cif');m=next(s.get_models())
 for chain in m:
  if pdb=='3bdj':
   ls=[x for x in chain if x.resname=='141'];cofactor=[x for x in chain if x.resname=='EAK']
   for r in ls:
    d=float(r['N8']-cofactor[0]['MO1']);print(pdb,chain.id,'ligand N8-Mo1 distance',d)
 print(pdb,json.load(open('/app/data/raw/'+pdb+'_entry.json'))['rcsb_entry_info']['resolution_combined'])
# 8J79 alternate coords direct literals from PDB downloaded, rather than labels.
rows=[]
for line in Path('/app/data/raw/8j79.cif').read_text().splitlines():
 if line.startswith('HETATM'):
  fields=line.split()
  if fields[5] in ['141','ZXF'] and ((fields[5]=='141' and fields[3]=='N8') or (fields[5]=='ZXF' and fields[3]=='MO')):
   rows.append({'ligand':fields[5],'atom':fields[3],'alt':fields[4],'occ':float(fields[13]),'seq':fields[18],'chain':fields[19],'xyz':list(map(float,fields[10:13]))})
for row in rows:print('8J79 het residue',row)
for l in [r for r in rows if r['ligand']=='141']:
 for m in [r for r in rows if r['ligand']=='ZXF']:
  if l['chain']==m['chain']:
   dist=np.linalg.norm(np.array(l['xyz'])-np.array(m['xyz']))
   if dist<8:print('8J79 same alt matching',l['alt'],m['alt'],'N8-Mo',dist,'occs',l['occ'],m['occ'])
print('Chemical identity PDB and PubChem',lig['chem_comp']['formula'],pc['MolecularFormula'],lig['rcsb_chem_comp_descriptor']['InChIKey']==pc['SMILES'] if 'SMILES' in pc else pc.keys())
