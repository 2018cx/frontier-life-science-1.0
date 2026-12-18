from pathlib import Path
import gemmi, numpy as np,pandas as pd,json,itertools
from Bio.Align import PairwiseAligner
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
ROOT=Path('/app');RAW=ROOT/'data/raw';DER=ROOT/'data/derived'
SEQ=''.join((RAW/'uniprot_P06280.fasta').read_text().splitlines()[1:])
# Validate raw PDB author sequence matches reference at each shared residue.
def scheme(pdb):
 b=gemmi.cif.read(str(RAW/f'{pdb}.cif')).sole_block()
 t=b.find('_pdbx_poly_seq_scheme.',['mon_id','auth_seq_num','pdb_strand_id','pdb_mon_id','auth_mon_id'])
 maps={}; mismatch=[]
 for i in range(len(t)):
  r=[str(t[i][j]) for j in range(5)]
  if r[2] not in ['A','B'] or r[1] in ['-','?']:continue
  maps[(r[2],int(r[1]))]=int(r[1])
  if 1<=int(r[1])<=len(SEQ):
   aa=gemmi.find_tabulated_residue(r[0]).one_letter_code.upper()
   if aa!=SEQ[int(r[1])-1]:mismatch.append((r[2],r[1],r[0],SEQ[int(r[1])-1]))
 return maps,mismatch
m,mis=scheme('3S5Y');aseq=''.join(SEQ[(u-1)] for (ch,p),u in m.items() if ch=='A')
print('3S5Y P06280 author-residue mismatches',len(mis),'mapped',len(m), 'chains',sorted(set(x[0] for x in m)),flush=True)
assert not mis
# Direct and chemistry primary records parsed from exact coordinate table; no wildcard cross-category overread.
b=gemmi.cif.read(str(RAW/'3S5Y.cif')).sole_block()
t=b.find('_atom_site.',['label_comp_id','label_atom_id','label_asym_id','label_alt_id','Cartn_x','Cartn_y','Cartn_z','type_symbol'])
DGJ=[]
for i in range(len(t)):
 r=[str(t[i][j]) for j in range(8)]
 if r[0]=='DGJ' and r[3]=='.':
  assert len(r[4:7])==3
  DGJ.append((r[1],np.array(list(map(float,r[4:7]))),r[7]))
print('DGJ heavy coordinate atoms',len(DGJ),'composition',[(n,e) for n,_,e in DGJ],flush=True)
assert len(DGJ)==22
assert sorted(e for _,_,e in DGJ)==sorted((['C']*6+['N']+['O']*4)*2)
# match component graph to Pubchem ideal names using exact Inchi of SDF then names.
pc=Chem.MolFromMolFile(str(RAW/'pubchem_migalastat.sdf'),removeHs=False)
ideal=Chem.MolFromMolFile(str(RAW/'DGJ_ideal.sdf'),removeHs=False)
for the,mol in [('identity',pc),('ideal',ideal)]:
 print(the,'formula',rdMolDescriptors.CalcMolFormula(mol),'InChIKey',Chem.MolToInchiKey(mol),'smiles',Chem.MolToSmiles(Chem.RemoveHs(Chem.Mol(mol))),flush=True)
print('identical Inchikeys',Chem.MolToInchiKey(pc)==Chem.MolToInchiKey(ideal),flush=True)
assert Chem.MolToInchi(pc)==Chem.MolToInchi(ideal)
# Atom graph isomorphism selects ideal elements vs explicit PDB names (six carbon, four oxygen, one nitrogen).
assert set(n for n,_,e in DGJ)=={'N5','C1','C2','C3','C4','C5','C6','O6','O2','O3','O4'}
st=gemmi.read_structure(str(RAW/'3S5Y.cif'));st.setup_entities();model=st[0]
contacts=[];pocketres={};dgrs=[]
for ci,ch in enumerate(model):
 for rr in ch:
  r=rr
  if r.name!='DGJ':continue
  lig=f'{ch.name}{r.seqid.num}'
  print(lig,'all atoms',[(a.name,a.element.name,a.occ,a.b_iso) for a in r])
  all_heavy=[a for a in r if a.element.name!='H']
  assert len(all_heavy)==11
  if r.name=='DGJ_dummy':pass
  for la in all_heavy:
   minwater=999.
   for pchain in ['A','B']:
    for pr in model[pchain]:
     if pr.entity_type.name!='Polymer':continue
     for pa in pr:
      if pa.element.name=='H':continue
      d=float(la.pos.dist(pa.pos))
      if d<minwater:minwater=d; closest=(pr.name,int(pr.seqid.num),67,True) if False else (pr.name,int(pr.seqid.num),pa.name)
      if d<=4.5:contacts.append({'ligand':lig,'ligand_atom':la.name,'distance_A':d,'residue':pr.name,'uniprot_pos':pr.seqid.num,'chain':pchain,'protein_atom':pa.name})
  within=[]
  for pr in model[ch.name]:
   if pr.entity_type.name!='Polymer':continue
   ds=[float(a.pos.dist(la.pos)) for la in all_heavy for a in pr if a.element.name!='H']
   d=min(ds);within.append((pr.name,pr.seqid.num,d))
  pocket={int(pos):(aa,round(d,3)) for aa,pos,d in within if d<=5.0};pocketres[lig]=pocket
  for name,pos in [('centroid',np.array([la.pos.tolist() for la in all_heavy]).mean(0))]:
   print(lig,'pocket(any<=5A)',pocket,flush=True)
  close = [(la.name,closest) for la in all_heavy]
  print(lig,'closest overall atoms',close,flush=True)
pd.DataFrame(contacts).to_csv(DER/'3S5Y_DGJ_protein_contacts_le4_5A.csv',index=False)
# PANCAN contact representative unique residue: explicitly backbone meaning differentiates unknown H atoms
ligp=[]
for ch in model:
 for rr in ch:
  r=rr
  if r.name!='DGJ':continue
  for la in r:
   if la.element.name not in ['O','N']:continue
   for pch in ['A','B']:
    for pr in model[pch]:
     if pr.entity_type.name!='Polymer':continue
     for pa in pr:
      if pa.element.name in ['O','N'] and pa.altloc in [' ','A'] and la.pos.dist(pa.pos)<=3.5:
       ligp.append({'ligand':f'{ch.name}{r.seqid.num}','lig_atom':la.name,'lig_element':la.element.name,'protein_chain':pch,'residue':pr.name,'uniprot_pos':pr.seqid.num,'protein_atom':pa.name,'distance_A':la.pos.dist(pa.pos),'hydrogen_bond_claim':'geometric N/O short contact; angle not computed; backbone N potentially donor, O acceptor'})
if not ligp:
 print('No protein N/O <=3.5A in current parser: bug; contacts below prove reachable',flush=True)
pd.DataFrame(ligp).to_csv(DER/'3S5Y_DGJ_N_O_contacts_le3_5A.csv',index=False)
print('N/O <=3.5A',pd.DataFrame(ligp).to_csv(index=False),flush=True)
# auth mapped pairwise same chain common positions via cif scheme, CAS atoms
# q = selected CA tuples; explicit Gemmi own superposition is supported: transform includes optimal rotation+translation.
def CAS(pdb,ch):
 st=gemmi.read_structure(str(RAW/f'{pdb}.cif'));st.setup_entities(); model=st[0]
 out={}
 for r in model[ch]:
  if r.entity_type.name=='Polymer':
   a=r.find_atom('CA','*')
   if a:out[int(r.seqid.num)]=np.array([a.pos.x,a.pos.y,a.pos.z])
 return out
compar=[]
for other,ch in [('3GXN','A'),('3GXN','B'),('1R46','A'),('1R46','B'),('3GXP','A'),('3GXT','A')]:
 bmap,bmis=scheme(other)
 # for known NAGA not read in this script
 a=CAS('3S5Y',ch); c=CAS(other,ch); common=sorted(set(a)&set(c))
 p1=[gemmi.Position(*a[x]) for x in common]; p2=[gemmi.Position(*c[x]) for x in common]
 assert len(common)>200
 sp=gemmi.superpose_positions(p1,p2)
 # Sup is ability pose transform p2 onto p1 - output each via transform apply
 shift=np.array([gemmi.Position(*c[x]).dist(gemmi.Position(*a[x])) if False else (sp.transform.apply(p2[i])-p1[i]).length() for i,x in enumerate(common)])
 rec={'other':other,'chain':ch,'n_CA':len(common),'bound_chain_CA_rmsd_A':sp.rmsd,'max_CA_shift_A':float(shift.max()),'max_position':int(common[int(shift.argmax())])}
 print('superposition',rec)
 print(super.__dict__ if False else dir(sp))
 pd.DataFrame({'uniprot_pos':common,'shift_A':shift}).to_csv(DER/f"3S5Y_{ch}_vs_{other}_common_CA_shifts.csv",index=False)
 compar.append(rec)
json.dump(compar,(DER/'3S5Y_apo_comparisons.json').open('w'),indent=2)
# within same chain 8A loci exactly D170,D231,W47, D203-207,D266 for contact robust dest.
for p in [47,92,93,98,134,140,142,161,164,170,203,204,205,206,207,231,266,267,269,270,356,358,377,382]:
 ds=[k for k,v in pocketres.items() if p in v]
 print('pocket residue GLA',p,SEQ[p-1],'pair data',ds, flush=True)
# local displacements on an independently apo 3GXN same common frame; store pocket residues radius5 bound ligand
# treat global shift and ligand-bound same-angle effects separately
for other,ch in [('3GXN','A'),('1R46','A')]:
 a=CAS('3S5Y',ch);c=CAS(other,ch); common=sorted(set(a)&set(c));p1=[gemmi.Position(*a[x]) for x in common];p2=[gemmi.Position(*c[x]) for x in common]; sp=gemmi.superpose_positions(p1,p2)
 shifts=[]
 for x in common:
  d=(sp.transform.apply(gemmi.Position(*c[x]))-gemmi.Position(*a[x])).length();shifts.append({'position':x,'class':'DGJ_5A' if x in pocketres[ch+str(801 if ch=='A' else 802)] else 'non_pocket_reference','shift_A':d})
 df=pd.DataFrame(shifts);print('pocket context',other,ch,df.groupby('class').shift_A.describe())
