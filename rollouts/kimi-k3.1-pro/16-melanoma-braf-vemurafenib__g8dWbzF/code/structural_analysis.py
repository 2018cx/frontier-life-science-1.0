import json,re,collections
from pathlib import Path
import numpy as np
import pandas as pd
from Bio.PDB import PDBParser,NeighborSearch
from xml.etree import ElementTree as ET

rows=[]
for pdb in ['3og7','4rzv']:
 structure=PDBParser(QUIET=True).get_structure(pdb,f'/app/data/{pdb}.pdb')[0]
 parser=ET.parse(f'/app/data/{pdb}_validation.xml')
 entry=next(iter(parser.getroot()))
 print('\nSTRUCTURE',pdb)
 for k in ['EXPDTA','PDB-resolution','PDB-R','PDB-Rfree','Fo_Fc_correlation','EDS_R']:
  print(k,entry.attrib.get(k))
 with open(f'/app/data/{pdb}.pdb') as f:lines=f.read().splitlines()
 print('SEQADV for R509 or V600')
 for line in lines:
  if line.startswith('SEQADV') and (re.search(r' (600|509) +',line) or (pdb=='4rzv' and '    600 ' in line)):
   print(line)
 print('ATOM VAL/GLU 600')
 for line in lines:
  if line.startswith('ATOM') and line[17:20] in ['VAL','GLU'] and line[22:26].strip()=='600':print(line)
 print('HETATM 032 residue IDs')
 ligids=collections.defaultdict(list)
 for line in lines:
  if line.startswith('HETATM') and line[17:20]=='032':
   ligids[(line[21],line[22:26].strip(),line[26].strip())].append(line)
 for l,v in ligids.items():print(l,'atoms',len(v),'formula atom elems',collections.Counter(x[76:78].strip() for x in v))
 for x in parser.getroot().iter('ModelledSubgroup'):
  if x.attrib.get('resname')=='032':print('ligand validation',x.attrib)
 for (chain,number,icode),atoms in ligids.items():
  ligand=next(r for r in structure[chain] if r.resname=='032' and str(r.id[1])==number and r.id[2].strip()==icode.strip())
  if chain!='A':continue
  # Contact protein atom list excludes water, ligand and engineered chain itself only when chain same.
  proteinatoms=[a for c in structure for r in c if r.id[0]==' ' for a in r]
  ns=NeighborSearch(proteinatoms)
  near=set(r for la in ligand for r in ns.search(la.coord,4.0,'R') if r.id[0]==' ')
  print(pdb,'chain',chain,'ligand atoms',len(list(ligand.get_atoms())),'contact residues <=4 A',sorted([r.resname+str(r.id[1]) for r in near],key=lambda x:int(''.join(c for c in x if c.isdigit()))))
  for syn,resnum,atom1,atom2 in [('CYS532',532,'SG','N***')]:
   pass
  contacts=[]
  for res in near:
   if res.id[1] not in [464,465,466,471,473,481,482,483,509,532,536,537,583,584,594,596,600]:continue
   for a in res:
    for b in ligand:
     d=np.linalg.norm(a.coord-b.coord)
     if d<4:contacts.append((res.resname,res.id[1],a.name,b.name,round(float(d),3)))
  print(pd.DataFrame(contacts,columns=['resname','resnum','protein_atom','ligand_atom','Angstrom']).sort_values('Angstrom').to_string(index=False))
 print('coords, formula cross-check')
 cc=json.load(open('/app/data/3og7_chemcomp.json')) if Path('/app/data/3og7_chemcomp.json').exists() else {}
# sequence equivalences rational domain
j=json.load(open('/app/data/uniprot_braf.json'))['sequence']['value']
print('\nReference domain residues P15056 457-717:',j[456:717],len(j[456:717]))
print('ATOM V600E residue 3og7: 600 GLU; no VAL at residue 600 (stored PDB atom lines).')
