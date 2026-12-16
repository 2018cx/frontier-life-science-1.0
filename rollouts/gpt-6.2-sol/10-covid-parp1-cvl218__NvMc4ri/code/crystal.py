import gzip, json, re, xml.etree.ElementTree as ET
from pathlib import Path
from collections import defaultdict
import numpy as np, gemmi
from rdkit import Chem
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.spatial.distance import cdist
D=Path('data/raw'); OUT=Path('analysis/tables')

def main():
 native=Chem.SDMolSupplier(str(D/'cvl.sdf'))[0]; deposited=Chem.SDMolSupplier(str(D/'IQM_ideal.sdf'))[0]; print('InChIKey (CVL218 / IQM)',Chem.MolToInchiKey(native),Chem.MolToInchiKey(deposited)); assert Chem.MolToSmiles(native)==Chem.MolToSmiles(deposited)
 structure=gemmi.read_structure(str(D/'8TNB.cif')); data=MMCIF2Dict(str(D/'8TNB.cif')); print('method, d_min, Rwork, Rfree, source',*[data.get(k) for k in ['_exptl.method','_refine.ls_d_res_high','_refine.ls_R_factor_R_work','_refine.ls_R_factor_R_free','_entity_src_gen.pdbx_gene_src_scientific_name']]);
 construct=re.sub(r'\s+','',data['_entity_poly.pdbx_seq_one_letter_code_can'][0]); canon=json.loads((D/'parp1_uniprot.json').read_text())['sequence']['value']; cat=canon[661:1011]
 alg=PairwiseAligner(); alg.mode='global'; alg.substitution_matrix=substitution_matrices.load('BLOSUM62'); alg.open_gap_score=-11;alg.extend_gap_score=-1
 a=alg.align(construct,cat)[0]; print('construct and P09874 662–1011 lengths, global identities/gaps/aligned columns:',len(construct),len(cat),a.counts().identities,a.counts().gaps,a.length)
 print('structure factor CIF'); rb=gemmi.as_refln_blocks(gemmi.cif.read(str(D/'8TNB-sf.cif')))[0]; print(rb.column_labels()); print('reflections',len(rb.make_miller_array()))
 maps=[]
 for mag,phase in [('pdbx_FWT','pdbx_PHWT'),('pdbx_DELFWT','pdbx_DELPHWT')]:
  ma=rb.transform_f_phi_to_map(mag,phase,sample_rate=3); st=np.array(ma,copy=False).std(); avg=np.array(ma,copy=False).mean(); maps.append((ma,avg,st)); print(mag,ma.nu,ma.nv,ma.nw,'mean/sigma',avg,st)
 v=ET.parse(gzip.open(D/'8tnb_validation.xml.gz')); metrics={e.attrib['chain']:e.attrib for e in v.iter('ModelledSubgroup') if e.attrib.get('resname')=='IQM'}
 table=[]
 for chain in structure[0]:
  ligs=[r for r in chain if r.name=='IQM']; protein=[r for r in chain if r.entity_type==gemmi.EntityType.Polymer];
  if not ligs:continue
  assert len(ligs)==1 and len(ligs[0])==deposited.GetNumHeavyAtoms()
  p=[a for r in protein for a in r if a.element.name!='H']; p_keys=[f'{r.name}{r.seqid.num}:{a.name}' for r in protein for a in r if a.element.name!='H'];
  ls=list(ligs[0]); mm=metrics[chain.name]; print('chain',chain.name,'ligand occupancy range',min(a.occ for a in ls),max(a.occ for a in ls),'RSCC',mm['rscc'],'RSR',mm['rsr'])
  d=cdist([a.pos.tolist() for a in ls],[a.pos.tolist() for a in p]); vals=[]
  for i,at in enumerate(ls):
   sig=[(mp.interpolate_value(at.pos)-mean)/sd for mp,mean,sd in maps]; j=np.argmin(d[i]); vals.append(sig); table.append((chain.name,at.name,*sig,p_keys[j],d[i,j]))
  vals=np.array(vals); print('  ligand 2mFo−DFc min/median, mFo−DFc min/max at atom centers:',round(min(vals[:,0]),3),round(np.median(vals[:,0]),3),round(min(vals[:,1]),3),round(max(vals[:,1]),3)); print('  closest intra-chain heavy-atom pair:',table[-len(ls)+np.unravel_index(np.argmin(d),d.shape)[0]][1:])
 import pandas as pd; pd.DataFrame(table,columns=['chain','lig_atom','twofofc_sigma','fofc_sigma','closest_protein_atom','distance_A']).to_csv(OUT/'8tnb_ligand_density.tsv',sep='\t',index=False)
if __name__=='__main__':main()
