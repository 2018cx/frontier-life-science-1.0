import json,numpy as np
from Bio.PDB import MMCIFParser
from Bio.Align import PairwiseAligner,substitution_matrices
from Bio.Seq import Seq
from pathlib import Path
ligand=json.load(open('/app/data/raw/rcsb_chemcomp_141.json'))
pc=json.load(open('/app/data/raw/pubchem_oxypurinol_properties.json'))['PropertyTable']['Properties'][0]
print('LIGAND identity: PDB141=',ligand['chem_comp']['name'],'formula=',ligand['chem_comp']['formula'],'InChIKey=',ligand['rcsb_chem_comp_descriptor']['InChIKey'],'PubChem=',pc['SMILES'],flush=True)
human=Seq(json.load(open('/app/data/raw/uniprot_P47989.json'))['sequence']['value'])
bovine=Seq(''.join(x for x in Path('/app/data/raw/uniprot_P80457_COW.fasta').read_text().splitlines() if not x.startswith('>')))
aligner=PairwiseAligner();aligner.mode='global';aligner.open_gap_score=-5;aligner.extend_gap_score=-0.5;aligner.substitution_matrix=substitution_matrices.load('BLOSUM62')
a=aligner.align(bovine,human)[0]
mapping={}
for (bs,be),(hs,he) in zip(*a.aligned):
 for i in range(be-bs):mapping[bs+i+1]=hs+i+1
contact_aa=[802,880,914,1009,1010,1079]
print('Bovine/human lengths',len(bovine),len(human),'alignment score',a.score)
print('Contact residue mapping',{r:mapping.get(r) for r in contact_aa})
print('Residue identity',[(r,bovine[r-1],human[mapping[r]-1]) for r in contact_aa])
results=[]
for pdb in ['3bdj','8j79']:
 print('\n',pdb,'entry title',json.load(open('/app/data/raw/'+pdb+'/polymer_entity.json')) if False else pdb)
 meta=json.load(open('/app/data/raw/'+pdb+'_entry.json'))['rcsb_entry_info']
 print('X-ray resolution',meta['resolution_combined'],'experimental method',meta['experimental_method'])
 s=MMCIFParser(QUIET=True).get_structure(pdb,'/app/data/raw/'+pdb+'.cif')
 model=next(s.get_models())
 for chain in model:
  ligands=[r for r in chain if r.resname=='141']
  molybdopterins=[r for r in chain if r.resname=='EAK']
  for ligand in ligands:
   n8=ligand['N8'];cofactors=[]
   for moco in molybdopterins:
    mo=moco['MO1'];distance=n8-mo
    n=n8.name+'-'+mo.name
    dist_out=float(distance)
    residuenear=[]
    for residue in chain:
     if residue.id[0]!=' ':continue
     closest=min(float(a.coord[0]**0+(atom-n8)**1) if False else float(atom-n8) for atom in residue)
     if closest<4:residuenear.append((residue.resname,residue.id[1],round(closest,3)))
    print('Chain',chain.id,'oxypurinol id',ligand.id[1],'N8-Mo',dist_out,'Å','contacts N8 <4 Å',residuenear)
    results.append({'pdb':pdb,'chain':chain.id,'N8_Mo_angstrom':dist_out,'N8_contacts':residuenear})
   ligand_atoms=list(ligand.get_atoms());protein=[atom for r in chain if r.id[0]==' ' for atom in r]
   contacts=sorted((round(float(p-la),3),la.parent.resname,la.parent.id[1],la.name) for la in ligand_atoms for p in protein if p-la<4)
   print('All protein contacts within 4 Å',contacts)
json.dump({'sequence_mapping':{str(k):int(v) for k,v in mapping.items()},'structure':results},open('/app/analysis/tables/oxypurinol_structure_analysis.json','w'),indent=2)
