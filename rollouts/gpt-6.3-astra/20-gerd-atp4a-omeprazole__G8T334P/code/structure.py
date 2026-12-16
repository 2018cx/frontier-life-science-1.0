import os,numpy as np
from Bio import PDB,SeqIO,Align
from Bio.SeqUtils import seq1
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
os.chdir(os.path.dirname(os.path.abspath(__file__)))
m=Chem.SDMolSupplier('ome2.sdf')[0];print(m.GetProp('_Name'),Chem.MolToSmiles(m),rdMolDescriptors.CalcMolFormula(m),m.GetSubstructMatches(Chem.MolFromSmarts('[#6]-S(=O)-[#6]')))
def dist(a,b):return min(x-y for x in a for y in b)
for name in ['5ylu','6jxh','6jxi']:
 model=PDB.PDBParser(QUIET=True).get_structure(name,name+'.pdb')[0];a,b=model['A'],model['B'];print(name)
 def prot(c):return [r for r in c if r.id[0]==' ']
 for c in (a,b):
  human=str(SeqIO.read(c.id+'.fa','fasta').seq);res=prot(c);pig=''.join(seq1(r.resname) for r in res);al=Align.PairwiseAligner(mode='global',match_score=2,mismatch_score=-1,open_gap_score=-10,extend_gap_score=-.2).align(pig,human)[0];pairs={res[i].id[1]:(j+1,human[j]) for i,j in al.indices.T if min(i,j)>=0};print(c.id,'identical,paired,reference',sum(seq1(c[i].resname)==h for i,(j,h) in pairs.items()),len(pairs),len(human));
  if c==a:mp=pairs
 ns=PDB.NeighborSearch([x for r in prot(a) for x in r]);print('AB pairs within 4A',len({(r,s) for s in prot(b) for y in s for r in ns.search(y.coord,4,'R')}))
 if name=='5ylu':
  lig=a['H_HKT',1101,' ']; print('ligand', [l.strip() for l in open('5ylu.pdb') if l.startswith('HETNAM') and 'HKT' in l]);
  for c in [a,b]:print(c.id,'nearest Cys SG distances to HKT',sorted((round(float(dist([r['SG']],lig)),2),r.id[1],mp.get(r.id[1]) if c==a else '') for r in prot(c) if 'SG' in r)[:5]);
  print('HKT contacts',[(r.id[1],r.resname,mp.get(r.id[1])) for r in prot(a) if dist(r,lig)<4]);continue
 for r in a:
  if r.resname not in ['K','RB']:continue
  ion=next(iter(r));oxy=[x for x in ns.search(ion.coord,3.5) if x.element=='O'];print(r.id[1],[(x.parent.id[1],x.parent.resname,x.name,round(float(x-ion),2),mp.get(x.parent.id[1])) for x in oxy]);
  if len(oxy)>=5:print('site to SG813',ion-a[813]['SG'])
