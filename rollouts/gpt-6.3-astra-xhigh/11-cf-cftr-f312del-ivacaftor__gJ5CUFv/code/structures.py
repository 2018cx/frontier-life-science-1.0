"""Audit deposited sequences, cross-check CCD identity and measure contacts directly from mmCIF."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from rdkit import Chem

base=Path(__file__).resolve().parent
src=base/'source'
out=base/'out'
reference=''.join((src/'P13569.fasta').read_text().splitlines()[1:])
window=reference[299:325]
mutant=reference[:311]+reference[312:]
mut_window=mutant[299:324]
seq1371=reference[:1370]+'Q'+reference[1371:]
assert len(reference)==1480 and reference[1370]=='E' and reference[507]=='F'
assert all(reference[:i-1]+reference[i:]==mutant for i in [310,311,312])

def read(pdb):
    return MMCIF2Dict(str(src/(pdb+'.cif')))

def coords(c):
    d=pd.DataFrame({k.split('.')[1]:v for k,v in c.items() if k.startswith('_atom_site.')})
    for col in ['Cartn_x','Cartn_y','Cartn_z','occupancy','B_iso_or_equiv']:
        d[col]=d[col].astype(float)
    d=d[(d.pdbx_PDB_model_num=='1') & (d.occupancy>0) & ~d.type_symbol.isin(['H','D'])].copy()
    assert not (d.label_alt_id!='.').any()
    d['resid']=d.auth_seq_id.astype(int)
    return d

def xyz(d):return d[['Cartn_x','Cartn_y','Cartn_z']].to_numpy()
def protein(d):return d[(d.auth_asym_id=='A')&(d.group_PDB=='ATOM')]
def drug(d):return d[d.label_comp_id=='VX7'].sort_values('label_atom_id')

def scan():
    print('Reference length',len(reference),'mutant',len(mutant),'residues 300-325',window,'after deletion',mut_window)
    print('residues 304-316',' '.join(reference[i-1]+str(i) for i in range(304,317)))
    (out/'deletion.fasta').write_text('>P13569_p.Phe312del_in_silico_sequence_only\n'+'\n'.join(mutant[i:i+60] for i in range(0,len(mutant),60))+'\n')
    refseq=json.loads((src/'P13569_all.json').read_text())['P13569']['PDB']
    cands={p.upper() for p,v in refseq.items() if min(a['unp_start'] for a in v)<=312<=max(a['unp_end'] for a in v)}
    cands.update(x['pdb_id'].upper() for x in json.loads((src/'P13569_pdb.json').read_text())['P13569'] if x['unp_start']<=312<=x['unp_end'])
    vx7={x['pdb_id'].upper() for x in json.loads((src/'VX7_pdb.json').read_text())['VX7']}
    print(len(refseq),'PDBe entries',len(cands),'spanning 312. VX7',sorted(vx7))
    ccd=read('VX7')
    descriptors=dict(zip(ccd['_pdbx_chem_comp_descriptor.type'],ccd['_pdbx_chem_comp_descriptor.descriptor']))
    ivacaftor=Chem.MolFromSmiles('CC(C)(C)c1cc(C(C)(C)C)c(O)cc1NC(=O)c1c[nH]c2ccccc2c1=O')
    assert Chem.MolToInchiKey(ivacaftor)==descriptors['InChIKey']==Chem.MolToInchiKey(Chem.MolFromSmiles(descriptors['SMILES']))
    print(ccd['_chem_comp.name'],ccd['_chem_comp.formula'],descriptors['InChIKey'],ivacaftor.GetNumHeavyAtoms())
    rows=[]
    for pdb in sorted(cands|vx7):
        c=read(pdb)
        i=max(range(len(c['_entity_poly.pdbx_seq_one_letter_code_can'])),key=lambda j:len(c['_entity_poly.pdbx_seq_one_letter_code_can'][j]))
        seq=''.join(c['_entity_poly.pdbx_seq_one_letter_code_can'][i].split())
        chain=c['_entity_poly.pdbx_strand_id'][i]
        unp=c['_struct_ref_seq.pdbx_db_accession'][c['_struct_ref_seq.pdbx_strand_id'].index(chain)]
        ligands=c.get('_pdbx_entity_nonpoly.comp_id',[])
        assert (unp=='P13569')==(pdb in cands)
        if pdb in cands:assert seq.count(window)==1 and mut_window not in seq
        if pdb in ['6O2P','6MSM','6O1V']:assert seq==seq1371+'SNSLEVLFQ'
        if pdb in ['8EIQ','8EIO']:assert seq==seq1371[:507]+seq1371[508:]
        rows.append(dict(pdb=pdb,accession=unp,chain=chain,length=len(seq),resolution_A=c['_em_3d_reconstruction.resolution'][0],
                         exact_WT_300_325=window in seq,del_window=mut_window in seq,local_label_id=seq.index(window)+13 if window in seq else None,
                         VX7='VX7' in ligands,nonpoly=' '.join(ligands),maps=' '.join(e for e in c.get('_pdbx_database_related.db_id',[]) if e.startswith('EMD-'))))
    df=pd.DataFrame(rows)
    df.to_csv(out/'inventory.csv',index=False)
    print(df.to_string(index=False))
    assert set(df[df.VX7].pdb)==vx7
    return df

def contacts(pdb,lig):
    c=read(pdb);d=coords(c);pr=protein(d);q=d[d.label_comp_id==lig]
    if lig=='VX7':assert len(q)==29
    dist=cdist(xyz(pr),xyz(q));rows=[]
    assert all(pr[pr.resid==j].label_comp_id.unique().tolist()==['PHE'] for j in (310,311,312))
    pr=pr.reset_index(drop=True)
    for j,group in pr.groupby('resid'):
        arr=dist[group.index];a,b=np.unravel_index(np.argmin(arr),arr.shape)
        row=dict(pdb=pdb,lig=lig,lig_auth_num=q.resid.iloc[0],lig_label_chain=q.label_asym_id.iloc[0],number=j,
                 residue=group.label_comp_id.iloc[0],prot_atom=group.label_atom_id.iloc[a],drug_atom=q.label_atom_id.iloc[b],dmin=arr.min())
        bb=group.label_atom_id.isin(['N','CA','C','O']).to_numpy()
        row['backbone_min']=arr[bb].min() if bb.any() else np.nan
        row['side_min']=arr[~bb].min() if (~bb).any() else np.nan
        for cutoff in [3.5,4,4.5,5]:
            row[f'pairs_{cutoff}']=(arr<=cutoff).sum()
            row[f'lig_atoms_{cutoff}']=(arr.min(axis=0)<=cutoff).sum()
        rows.append(row)
    results=pd.DataFrame(rows)
    print(pdb,lig,len(q),'heavy atoms,',len(pr),'protein atoms')
    print(results[(results.dmin<=5)|results.number.isin([310,311,312,313])].to_string(index=False))
    for cutoff in [3.5,4,4.5,5]:
        count=results[f'pairs_{cutoff}']; f=int(count[results.number==312].iloc[0]);print('cutoff',cutoff,'F312',f,'total pairs',count.sum(),'residues',(count>0).sum(),'rank',int((count>f).sum()+1) if f else '-')
    return results

def gap_checks(pdb):
    pr=protein(coords(read(pdb)))
    def atom(i,name):
        x=xyz(pr[(pr.resid==i)&(pr.label_atom_id==name)]);assert len(x)==1
        return x[0]
    return [dict(pdb=pdb,skipped=j,C_N_A=np.linalg.norm(atom(j-1,'C')-atom(j+1,'N')),
              adjacent_C_N_A=np.linalg.norm(atom(j-1,'C')-atom(j,'N')),
              CA_CA_A=np.linalg.norm(atom(j-1,'CA')-atom(j+1,'CA'))) for j in [310,311,312]]

if __name__=='__main__':
    scan()
    df=pd.concat([contacts(p,lig) for p,lig in [('6O2P','VX7'),('8EIQ','VX7'),('6O1V','LJP'),('8EIQ','CV6'),('8EIQ','WJX')]],ignore_index=True)
    df.to_csv(out/'contacts.csv',index=False)
    gaps=pd.DataFrame(gap_checks('6O2P')+gap_checks('8EIQ'))
    print(gaps.to_string(index=False));gaps.to_csv(out/'gap_checks.csv',index=False)
