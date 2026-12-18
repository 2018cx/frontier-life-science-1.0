import json,math
import numpy as np
from Bio.PDB import MMCIFParser
from Bio.Align import PairwiseAligner
from Bio.SeqUtils import seq1
from rdkit import Chem
# Verify the PDB ligand graph equals deucravacitinib after removing isotope labels.
pub=Chem.SDMolSupplier('/app/analysis/drug/deucravacitinib_pubchem.sdf',removeHs=False)[0]
pdb=Chem.SDMolSupplier('/app/analysis/drug/LB7_ideal.sdf',removeHs=False)[0]
def norm(m):
 m=Chem.Mol(m)
 for a in m.GetAtoms(): a.SetIsotope(0)
 return Chem.MolToSmiles(Chem.RemoveHs(m),isomericSmiles=True)
print('DRUG GRAPH CHECK')
print('PubChem deucravacitinib isotope-normalized:',norm(pub))
print('PDB LB7 isotope-normalized:',norm(pdb))
print('exact normalized graph match:',norm(pub)==norm(pdb))
# Coordinate contacts in both crystallographic copies.
s=MMCIFParser(QUIET=True).get_structure('x','/app/analysis/drug/6NZP.cif')[0]
allcontacts={}; polar={}; waterbridge={}
for chain in s:
 lig=[r for r in chain if r.resname=='LB7'][0]
 lig_atoms=[a for a in lig.get_atoms() if a.element!='H']
 prot=[r for r in chain if r.id[0]==' ']
 con=[]
 for r in prot:
  pa=[a for a in r.get_atoms() if a.element!='H']
  dmin=min(lig_atoms[i]-pa[j] for i in range(len(lig_atoms)) for j in range(len(pa)))
  if dmin<=4.5: con.append((int(r.id[1]),r.resname,float(dmin)))
 allcontacts[chain.id]=con
 pol=[]
 for r in prot:
  for a in r.get_atoms():
   if a.element not in ['N','O']: continue
   for la in lig_atoms:
    if la.element not in ['N','O']: continue
    dd=float(la-a)
    if dd<=3.5: pol.append((int(r.id[1]),r.resname,a.name,la.name,round(dd,2)))
 polar[chain.id]=pol
 # water bridge: ligand polar atom to water O <=3.5 and water O to protein polar atom <=3.5
 wb=[]
 waters=[r for r in chain if r.resname=='HOH']
 for w in waters:
  wo=w['O'];
  lhits=[(la.name,float(la-wo)) for la in lig_atoms if la.element in ['N','O'] and float(la-wo)<=3.5]
  if not lhits: continue
  for r in prot:
   for a in r.get_atoms():
    if a.element in ['N','O'] and float(a-wo)<=3.5:
     wb.append((w.id[1],lhits,a.get_parent().resname,int(a.get_parent().id[1]),a.name,round(float(a-wo),2)))
 waterbridge[chain.id]=wb
print('\nLIGAND CONTACTS (minimum heavy-atom distance <=4.5 A)')
for ch in ['A','B']:
 print(ch,allcontacts[ch])
print('\nPOSSIBLE DIRECT POLAR CONTACTS (N/O <=3.5 A)')
for ch in ['A','B']: print(ch,polar[ch])
print('\nWATER-MEDIATED POLAR BRIDGES')
for ch in ['A','B']: print(ch,waterbridge[ch])
ca={x[0]:x for x in allcontacts['A']}; cb={x[0]:x for x in allcontacts['B']}
shared=sorted(set(ca)&set(cb))
print('\nSHARED CONTACT RESIDUES',[(i,ca[i][1],round(max(ca[i][2],cb[i][2]),2)) for i in shared])
# Compare shared contact positions with JAK1 JH2 sequence.
t=json.load(open('/app/analysis/drug/P29597_uniprot.json')); j=json.load(open('/app/analysis/drug/P23458_uniprot.json'))
ts=t['sequence']['value']; js=j['sequence']['value']
tdom=ts[589-1:875]; jdom=js[583-1:855]
aligner=PairwiseAligner(); aligner.mode='global'; aligner.match_score=2; aligner.mismatch_score=-1; aligner.open_gap_score=-10; aligner.extend_gap_score=-0.5
al=aligner.align(tdom,jdom)[0]
tmap={};jmap={}
for (ts0,ts1),(js0,js1) in zip(al.aligned[0],al.aligned[1]):
 for k in range(int(ts1-ts0)):
  tmap[589+int(ts0)+k]=583+int(js0)+k
  jmap[583+int(js0)+k]=589+int(ts0)+k
print('\nCONTACT CONSERVATION IN JAK1 KINASE-1 DOMAIN (sequence alignment, not a JAK1-drug structure)')
for r,resname,d in [(i,ca[i][1],max(ca[i][2],cb[i][2])) for i in shared]:
 q=tmap.get(r); jres=js[q-1] if q else '-'
 print(r,resname,'->',q,jres,'identical' if jres==seq1(resname) else 'changed',f'min_dist_A={d:.2f}')
print('aligned_identical',sum(1 for r in shared if tmap.get(r) and js[tmap[r]-1]==seq1(ca[r][1])),'of',len(shared))
