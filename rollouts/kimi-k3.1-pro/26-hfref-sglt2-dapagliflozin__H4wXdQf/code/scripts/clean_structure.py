from Bio.PDB import MMCIFParser,Superimposer
from Bio.Align import PairwiseAligner,substitution_matrices
from pathlib import Path
import numpy as np,pandas as pd,json,requests,time
raw=Path('/app/analysis/raw');out=Path('/app/analysis/tables')
ids=['8HEZ','7VSI','7YNJ','7YNK','7YNI']
structures={id:MMCIFParser(QUIET=True).get_structure(id,raw/(id+'.cif'))[0]['A'] for id in ids}
chain=structures['8HEZ'];lig=next(r for r in chain if r.resname=='LE6')
rows=[]
for res in chain:
 if res.id[0]!=' ':continue
 for a in res:
  for b in lig:
   rows.append({'residue':res.id[1],'aa':res.resname,'protein_atom':a.name,'protein_element':a.element,'ligand_atom':b.name,'ligand_element':b.element,'distance_A':np.linalg.norm(a.coord-b.coord)})
t=pd.DataFrame(rows);t['contact_4A']=t.distance_A<=4
t['hbond_candidate_3_5A']=(t.distance_A<=3.5)&t.protein_element.isin(['O','N'])&t.ligand_element.isin(['O','N'])
t.to_csv(out/'8HEZ_contacts.tsv',sep='\t',index=False)
close=t[t.contact_4A].groupby(['residue','aa']).distance_A.min().reset_index()
close.to_csv(out/'8HEZ_pocket_summary.tsv',sep='\t',index=False)
print('Structure: 8HEZ (human SLC5A2 chain A), LE6 chain A 802; 2.8 A cryoEM; heavy atoms, missing:',28-len(lig), 'ligand heavy atoms expected 28')
print(close.to_string(index=False))
print('Na centroid distance:',np.linalg.norm(next(iter(next(iter(r for r in chain if r.resname=='NA')))).coord-lig.center_of_mass()))
seqs=[]
for id in ['P31639','P13866']:
 seqs.append(''.join(l.strip() for l in open(raw/(id+'.fasta')) if not l.startswith('>')))
al=PairwiseAligner();al.mode='global';al.substitution_matrix=substitution_matrices.load('BLOSUM62');al.open_gap_score=-10;al.extend_gap_score=-.5
align=al.align(*seqs)[0];z=align.aligned
map2={}
for (a,b),(c,d) in zip(*z):
 map2.update({i:j for i,j in zip(range(a,b),range(c,d))})
rows=[]
for x in close.itertuples():
 i=x.residue-1;j=map2.get(i);rows.append({'SGLT2_position':i+1,'SGLT2_aa':seqs[0][i],'SGLT1_position':j+1 if j is not None else None,'SGLT1_aa':seqs[1][j] if j is not None else None,'conserved':j is not None and seqs[0][i]==seqs[1][j]})
mapdf=pd.DataFrame(rows);mapdf.to_csv(out/'sglt1_pocket_residue_comparison.tsv',sep='\t',index=False)
print('Pocket mapping');print(mapdf.to_string(index=False));print('Conserved',mapdf.conserved.sum(),len(mapdf))
print('exact sequence alignment identical',sum(x==y for a0 in [str(align[0])] for x,y in zip(a0,str(align[1])) if x!='-' and y!='-'),'aligned',sum(x!='-' and y!='-' for x,y in zip(str(align[0]),str(align[1]))))
def compare(id,mapper=None):
 a={r.id[1]:r['CA'] for r in chain if r.id[0]==' ' and 'CA' in r}
 b={r.id[1]:r['CA'] for r in structures[id] if r.id[0]==' ' and 'CA' in r}
 pairs=[r for r in a if mapper is None and r in b] if mapper is None else [r for r in a if mapper.get(r-1) is not None and mapper[r-1]+1 in b]
 s=Superimposer();s.set_atoms([a[r] for r in pairs],[b[r if mapper is None else mapper[r-1]+1] for r in pairs]);rms=s.rms
 residues=[int(r) for r in sorted(close.residue) if r in a and mapper is None and r in b] if mapper is None else []
 diff=[]
 if mapper is None:s.apply(list(b.values()))
 for r in residues: diff.append({'residue':r,'CA_displacement_A':float(np.linalg.norm(a[r].coord-b[r].coord))})
 return {'PDB':id,'CA_pairs':len(pairs),'RMSD_A':rms,'contact_CA_displacement':diff,'mean_contact_CA_displacement_A':float(np.mean([x['CA_displacement_A'] for x in diff])) if diff else None}
results=[]
for id in ['7VSI','7YNJ','7YNK','7YNI']:
 r=compare(id,map2 if id=='7YNI' else None);results.append(r);print('State',id,'RMSD',r['RMSD_A'],'nCA',r['CA_pairs'],'contact mean A',r['mean_contact_CA_displacement_A'])
(out/'structural_states.json').write_text(json.dumps(results,indent=2))
# chemical identity: connectivity comparison of deposited descriptor and PubChem own files.
pc=requests.get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/9887712/property/Title,MolecularFormula,IUPACName,InChIKey,CanonicalSMILES,IsomericSMILES/JSON',timeout=60).json()
(raw/'dapagliflozin_identity.json').write_text(json.dumps(pc))
cc=requests.get('https://data.rcsb.org/rest/v1/core/chemcomp/LE6',timeout=60).json()
(raw/'rcsb_LE6_chemcomp.json').write_text(json.dumps(cc))
from rdkit import Chem
formula=pc['PropertyTable']['Properties'][0]['MolecularFormula']
print('PubChem',formula,'PDB chemcomp formula',cc['chem_comp']['formula'],'atoms',len(lig))
print('InChIkey',pc['PropertyTable']['Properties'][0]['InChIKey'])
for aid in [441048,441050]:
 df=pd.read_csv(raw/f'pubchem_assay_{aid}_concise.csv');row=df[df.CID==9887712]
 print('Assay',aid,row[['Target Accession','Activity Value [uM]','Activity Name','Assay Name']].to_dict('records'))
ratio=float(df[df.CID==9887712]['Activity Value [uM]'].iloc[0])
df2=pd.read_csv(raw/'pubchem_assay_441048_concise.csv');value=float(df2[df2.CID==9887712]['Activity Value [uM]'].iloc[0])
print('SGLT1 IC50 / SGLT2 IC50 across assays =',ratio/value)
