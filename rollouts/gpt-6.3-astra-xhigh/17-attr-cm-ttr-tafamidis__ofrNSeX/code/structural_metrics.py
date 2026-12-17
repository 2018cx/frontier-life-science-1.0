from Bio.PDB import MMCIFParser, is_aa, Superimposer
from Bio.SeqUtils import seq1
from Bio import pairwise2
from scipy.spatial.distance import cdist
import numpy as np
from pathlib import Path

ROOT=Path('/app/analysis')
ids=['1F41','1DVQ','3TCT','6E6Z','6E72','6E74','8E7D','9D21','8TDN','8TDO','9BDM','9BDR','9NNN']

def path_for(pid):
 p=ROOT/f'{pid}-assembly1.cif'
 if not p.exists(): p=ROOT/f'{pid}.cif'
 return p

def aa_residues(chain): return [r for r in chain if is_aa(r,standard=False)]
def heavy_atoms(residues): return [a for r in residues for a in r if a.element not in ('H','D')]
def atom_matrix(atoms): return np.array([a.coord for a in atoms],float)
def sequence(chain): return ''.join(seq1(r.resname, custom_map={'UNK':'X'}) for r in aa_residues(chain))

parser=MMCIFParser(QUIET=True)
structures={pid:parser.get_structure(pid,str(path_for(pid))) for pid in ids}
print('## Tafamidis-complex structures: ligand-protein distances')
for pid in ['3TCT','6E6Z','6E72','6E74']:
 model=structures[pid][0]
 proteins={c.id:heavy_atoms(aa_residues(c)) for c in model}
 ligs=[]
 for c in model:
  for r in c:
   if r.resname=='3MI': ligs.append((c.id,r,heavy_atoms([r])))
 print(f'\n{pid}: chains={list(proteins)}, 3MI_ligands={len(ligs)}')
 for chain_id,lig,la in ligs:
  out=[]
  for cid,pa in proteins.items():
   d=cdist(atom_matrix(la),atom_matrix(pa))
   near=np.where(d<4.0)
   resids={pa[j].get_parent().id[1] for j in near[1]}
   pairs={(la[i].get_parent().id[1],pa[j].get_parent().id[1]) for i,j in zip(*near)}
   if len(near[0]):out.append((cid,int(len(near[0])),len(resids),round(float(d.min()),2)))
  print(' ligand chain',chain_id,'atoms',len(la),'mean_occ',round(float(np.mean([a.occupancy for a in la if a.occupancy is not None])),2),'contacts<4A by protein chain:',out)

print('\n## Protein-protein inter-chain contacts per assembled tetramer')
for pid in ['1F41','1DVQ','3TCT','6E6Z','6E72','6E74']:
 model=structures[pid][0]
 chs=[c for c in model if aa_residues(c)]
 print('\n'+pid)
 for i,a in enumerate(chs):
  for b in chs[i+1:]:
   aa=heavy_atoms(aa_residues(a)); bb=heavy_atoms(aa_residues(b))
   d=cdist(atom_matrix(aa),atom_matrix(bb))
   pairs=set()
   for x,y in zip(*np.where(d<5.0)):
    pairs.add((aa[x].get_parent().id[1],bb[y].get_parent().id[1]))
   print(f'{a.id}-{b.id}: atom_pairs<5A={int((d<5).sum())}, residue_pairs={len(pairs)}, minA={d.min():.2f}')

print('\n## WT apo to WT-bound coordinate superposition (chain A, matching C-alpha residues)')
for p_bound in ['3TCT','6E6Z']:
 apo=structures['1F41'][0]['A']; bound=structures[p_bound][0]['A']
 fixed=[]; moving=[]
 for r in aa_residues(apo):
  if r.id[0]==' ' and r.id in bound and 'CA' in r and 'CA' in bound[r.id]:
   fixed.append(r['CA']); moving.append(bound[r.id]['CA'])
 sup=Superimposer(); sup.set_atoms(fixed,moving)
 print(p_bound,'matched CA',len(fixed),'RMSD_A',round(sup.rms,3))

print('\n## Patient-heart fibril assembly sequences vs mature TTR (UniProt mature sequence supplied below)')
canonical='GPTGTGESKCPLMVKVLDAVRGSPAINVAVHVFRKAADDTWEPFASGKTSESGELHGLTTEEEFVEGIYKV...'
for pid in ['8E7D','9D21','8TDN','8TDO','9BDM','9BDR','9NNN']:
 model=structures[pid][0]
 seqs=[]
 for c in model:
  if aa_residues(c):
   s=sequence(c)
   if s not in seqs: seqs.append(s)
 print(pid,'unique_model_seqs',len(seqs),'sequence_A',seqs[0] if seqs else '')
