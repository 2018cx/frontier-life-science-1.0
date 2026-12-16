from pathlib import Path
import gzip, xml.etree.ElementTree as ET
import numpy as np
from scipy.spatial.distance import cdist
from rdkit import Chem
from Bio.PDB import MMCIFParser, Superimposer
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1
from Bio import Align
D=Path('/app/data'); lig=MMCIF2Dict(D/'rcsb_lig'); d=MMCIF2Dict(D/'8zml.cif'); parser=MMCIFParser(QUIET=True)
key=Chem.MolToInchiKey(next(iter(Chem.SDMolSupplier(str(D/'rentosertib.sdf')))))
pdbkey=[s for s,t in zip(lig['_pdbx_chem_comp_descriptor.descriptor'],lig['_pdbx_chem_comp_descriptor.type']) if t=='InChIKey'][0]
print('PubChem SDF vs CCD InChIKeys:',key,pdbkey); assert key==pdbkey
seq=''.join((D/'TNIK.fasta').read_text().splitlines()[1:]); construct=d['_entity_poly.pdbx_seq_one_letter_code_can'][0].replace('\n',''); alg=Align.PairwiseAligner(); alg.mode='local'; alg.match_score=2;alg.mismatch_score=-2;alg.open_gap_score=-7;alg.extend_gap_score=-1
ali=alg.align(seq,construct)[0]; print('UniProt/construct alignment',ali.aligned.tolist(),ali.counts()); print('PDB metadata',*[d.get('_'+x) for x in ('exptl.method','refine.ls_d_res_high','refine.ls_R_factor_R_work','refine.ls_R_factor_R_free')]);
structure=parser.get_structure('drug',D/'8zml.cif')[0]; ref=parser.get_structure('ATP analog',D/'7xzr.cif')[0]
nucs=[(c.id,r) for c in ref for r in c if r.resname=='ANP']; print('nucleotide chains:',[(c,r.id[1]) for c,r in nucs]);
root=ET.parse(gzip.open(D/'8zml-validation.xml.gz'))
for r in root.findall('ModelledSubgroup'):
 if r.get('resname')=='A1D8H':print('wwPDB ligand validation', {k:r.get(k) for k in ['chain','resnum','rscc','rsr','EDIAm','OPIA','mogul_bonds_rmsz']})
for ch in structure:
 prot={r.id[1]:r for r in ch if r.id[0] in (' ','H_TPO') and 'CA' in r}; lm=[r for r in ch if r.resname=='A1D8H'];
 if not lm:continue
 la=[a for a in lm[0] if a.element not in ('H','D')]; X=np.array([a.coord for a in la]);
 print('ligand chain, heavy count, occupancy range, B mean:',ch.id,len(la),min(a.occupancy for a in la),max(a.occupancy for a in la),np.mean([a.bfactor for a in la]))
 for i,r in prot.items():
  a=[a for a in r if a.element not in ('H','D')]; ds=cdist(X,[x.coord for x in a]); ij=np.unravel_index(np.argmin(ds),ds.shape); dist=ds[ij];
  if dist<=4: print(' contact',i,r.resname,la[ij[0]].name,a[ij[1]].name,round(dist,2))
 for rc,nuc in nucs:
  # Backbone positions on matching residue numbers, omit termini, gly-rich loop, and activation segment for rigid core fit.
  rp={r.id[1]:r for r in ref[rc] if r.id[0] in (' ','H_TPO') and 'CA' in r};
  idx=[i for i in sorted(prot.keys() & rp.keys()) if (45<=i<=150 or 180<=i<=280) and prot[i].resname==rp[i].resname]; s=Superimposer();s.set_atoms([prot[i]['CA'] for i in idx],[rp[i]['CA'] for i in idx]); rot,tr=s.rotran
  na=[a for a in nuc if a.element not in ('H','D')]; Y=np.array([a.coord for a in na])@rot+tr; dist=cdist(X,Y);
  adenine={'N9','C8','N7','C5','C6','N6','N1','C2','N3','C4'}
  print('align drug/ref',ch.id,rc,'CAs',len(idx),'RMSD',round(s.rms,3),'min dist',round(dist.min(),3),'overlap <2Å drug/ANP atoms',sum(dist.min(axis=1)<2),sum(dist.min(axis=0)<2),'adenine',[(a.name,round(x,2)) for a,x in zip(na,dist.min(axis=0)) if a.name in adenine])
