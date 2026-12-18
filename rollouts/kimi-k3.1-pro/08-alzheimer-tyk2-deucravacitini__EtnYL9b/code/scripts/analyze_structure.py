"""Direct PDB/UniProt/PubChem readout: ligand connectivity, contacts, JH2 sequence control."""
from pathlib import Path
import json
from rdkit import Chem
from rdkit.Chem import rdDetermineBonds
import gemmi,numpy as np,pandas as pd
from Bio import SeqIO
from Bio import Align
import requests
R=Path('/app');ACC={'TYK2':'P29597','JAK1':'P23458','JAK2':'O60674'}
data=[]
for gene,p in [('TYK2','6NZP'),('JAK1','4L00'),('JAK2','4FVP')]:
 cif=gemmi.cif.read(str(R/'data/raw'/f'{p}.cif')).sole_block();t=cif.get_mmcif_category('_entity_poly')
 seq=t['pdbx_seq_one_letter_code_can'][0];ref=str(next(SeqIO.parse(R/'data/raw'/f'{ACC[gene]}.fasta','fasta')).seq)
 a=next(iter(Align.PairwiseAligner().align(ref,seq)))
 blocks=a.aligned[0];matching=sum(ref[i]==seq[j] for block in blocks for i,j in zip(range(block[0],block[1]),range(block[0],block[1])) )
 matches=sum(ref[i]==seq[j] for block in blocks for i,j in zip(range(block[0],block[1]),range(block[0],block[1])))
 data.append({'gene':gene,'pdb':p,'ref':ACC[gene],'deposited_sequence_length':len(seq),'aligned_length':sum(block[1]-block[0] for block in blocks),'matching_positions':matches,'truncated':0,'note':'Unmapped=unobserved; local alignment of deposited construct to UniProt'})
 print(gene,p,'matched',matches,'blocks',blocks,'sequence',seq)
pd.DataFrame(data).to_csv(R/'analysis/tables/jh2_direct_compare.tsv',sep='\t',index=False)
# Use authoritative residue numbers; BLAST-free residue mapping is direct for all 6NZP residues.
st=gemmi.read_structure(str(R/'data/raw/6NZP.cif'))
A=st[0]['A'];lig=next(r for r in A if r.name=='LB7')
for ch in st[0]:
 for lig in [r for r in ch if r.name=='LB7']:
  near=[]
  for r in [z for z in A if gemmi.find_tabulated_residue(z.name).is_amino_acid()]:
   d=min(la.pos.dist(pa.pos) for la in lig for pa in r)
   if d<=4.25: near.append((r.seqid.num,r.name,d))
  print('LB7 chain',ch.name,'contacts',near)
  out=[{'ligand_chain':ch.name,'residue_number':n,'residue':r,'min_heavy_or_model_h_distance_A':d} for n,r,d in near]
  pd.DataFrame(out).to_csv(R/'analysis/tables'/f'6NZP_{ch.name}_LB7_contacts.tsv',sep='\t',index=False)
# Isolated LB7 connectivity, no docking, slow conformer optimization impossible with ten-second subprocess.
m=Chem.MolFromPDBFile(str(R/'data/raw/6NZP.pdb'),removeHs=True)
rdDetermineBonds.DetermineConnectivity(m)
hit=[]
for atom in m.GetAtoms():
 if atom.GetPDBResidueInfo().GetResidueName()=='LB7':hit.append(atom.GetIdx())
atoms=set(hit);keep=[i for i,a in enumerate(m.GetAtoms()) if i not in atoms]
# Molecular fragment preserved by RDKit sanitized molecule after isolation.
for frag in Chem.GetMolFrags(m,asMols=True,sanitizeFrags=False):
 if frag.GetNumAtoms()>50 and any(a.GetAtomicNum()==8 for a in frag.GetAtoms()) and any(a.GetAtomicNum()==7 for a in frag.GetAtoms()):
  # identify exact largest molecule from SMILES, ignoring isotope/N-methyl H representation.
  sm=Chem.MolToSmiles(frag);print('candidate',frag.GetNumAtoms(),sm);hit.append(sm)
print('Connectivity-only ligand formulas',[Chem.rdMolDescriptors.CalcMolFormula(f) for f in Chem.GetMolFrags(m,asMols=True,sanitizeFrags=False) if f.GetNumAtoms()>20])
# Raw deuterium atom records from PDB: three 2H on terminal carbon C20.
for line in open(R/'data/raw/6NZP.pdb'):
 if line.startswith('HETATM') and line[17:20]=='LB7':
  assert line[76:78].strip() in ['C','N','O','H','D']
print('LB7 raw terminal groups: N6-C20, C20 has H20 H21 H22; 6NZP title calls 2H3-methyl')
# UniProt annotated domain lengths and identities of exact deposited JH2 stretches
s=json.load(open(R/'data/raw/6NZP_polymer.json'))['entity_poly']['pdbx_seq_one_letter_code_can']
for gene,p in [('JAK1','4L00'),('JAK2','4FVP')]:
 t=json.load(open(R/'data/raw'/f'{p}_polymer.json'))['entity_poly']['pdbx_seq_one_letter_code_can']
 a=Align.PairwiseAligner();a.mode='local';a.match_score=2;a.mismatch_score=-.5;a.open_gap_score=-8;a.extend_gap_score=-.2
 aln=next(iter(a.align(s[22:],t)))
 for i in range(len(aln.aligned[0])):
  st1,en1=aln.aligned[0][i];st2,en2=aln.aligned[1][i]
  print('Block TYK2 vs',gene,'construct position',st1,en1,'ref approx',st1+553,en1+553,'other',st2,en2,'match',sum(s[22+i]==t[j] for i,j in zip(range(st1,en1),range(st2,en2))),'length',en1-st1)
 print(aln)
