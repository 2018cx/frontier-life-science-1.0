from pathlib import Path
import numpy as np,pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem,Descriptors,rdMolDescriptors
from Bio.PDB import MMCIFParser, PDBIO, Select
from meeko import MoleculePreparation,PDBQTMolecule,PDBQTReceptor,RDKitMolCreate
from vina import Vina
root=Path('/app/data/structures'); out=Path('/app/analysis/docking');out.mkdir(exist_ok=True)
parser=MMCIFParser(QUIET=True)
st=parser.get_structure('4P6E',str(root/'4P6E.cif'))
chain=st[0]['A']
for res in list(chain):
    if res.id[0].startswith('W') or (res.id[0].startswith('H_') and res.get_resname()!='2FC'):
        chain.detach_child(res.id)
lig=chain[('H_2FC',302,' ')]
center=np.mean(np.array([a.coord for a in lig]),axis=0).tolist()
class OneChain(Select):
    def accept_chain(self,c): return c.id=='A'
io=PDBIO();io.set_structure(st[0]);io.save(str(out/'4P6E_receptor_dry.pdb'),OneChain())
native=Chem.MolFromMolFile(str(root/'2FC_ideal.sdf'),removeHs=False)
print('Native reference',rdMolDescriptors.CalcMolFormula(native),'center',center,flush=True)
receptor=None

receptor_string=(out/'4P6E_receptor.pdbqt').read_text()
(out/'4P6E_receptor.pdbqt').write_text(receptor_string)
smiles={'riluzole':'NC1=NC2=CC=C(OC(F)(F)F)C=C2S1','noncovalent_ligand_2FC':'CN1CCN(CC1)C(=O)Nc2ccc3c(c2)[C@@H](CCC3)NC(=O)c4ccccc4','decoy_2amino_benzothiazole':'NC1=NC2=CC=CC=C2S1'}
rows=[]
for name,smi in smiles.items():
    for repeat in range(3):
        m=Chem.AddHs(Chem.MolFromSmiles(smi))
        ps=AllChem.ETKDGv3();ps.randomSeed=987+repeat*17
        if AllChem.EmbedMolecule(m,ps)!=0:raise RuntimeError('embedding failed')
        AllChem.MMFFOptimizeMolecule(m,maxIters=1000)
        prep=MoleculePreparation()
        prep.prepare(m)
        lig_string=prep.write_pdbqt_string()
        v=Vina(sf_name='vina',seed=4599+repeat)
        v.set_receptor(str(out/'4P6E_receptor.pdbqt'))
        (out/f'{name}_seed{4599+repeat}_ligand.pdbqt').write_text(lig_string)
        v.set_ligand_from_file(str(out/f'{name}_seed{4599+repeat}_ligand.pdbqt'))
        v.compute_vina_maps(center=center,box_size=[20,20,20])
        v.dock(exhaustiveness=32,n_poses=20)
        energies=np.array(v.energies(n_poses=20,energy_range=8.0))
        poses=v.poses(n_poses=20,energy_range=8.0)
        (out/f'{name}_seed{4599+repeat}_poses.pdbqt').write_text(poses)
        rows.append({'name':name,'seed':4599+repeat,'top_score_kcal_per_mol':float(energies[0,0]),'pose_count':len(energies),'heavy_atoms':m.GetNumHeavyAtoms(),'MW':Descriptors.MolWt(m),'rotatable_bonds':Descriptors.NumRotatableBonds(m)})
        print('RUN',rows[-1],flush=True)
pd.DataFrame(rows).to_csv(out/'dock_replicates.csv',index=False)
x=pd.DataFrame(rows)
summary=x.groupby(['name','heavy_atoms','rotatable_bonds']).agg(n_seeds=('seed','count'),mean_top_score=('top_score_kcal_per_mol','mean'),sd_top_score=('top_score_kcal_per_mol','std'),worst_top_score=('top_score_kcal_per_mol','max'),best_top_score=('top_score_kcal_per_mol','min'),score_span=('top_score_kcal_per_mol',lambda v:v.max()-v.min())).reset_index()
summary['logP_rdkit']=summary.name.map({n:Descriptors.MolLogP(Chem.MolFromSmiles(s)) for n,s in smiles.items()})
summary.to_csv(out/'docking_summary.csv',index=False)
print(summary.to_string(index=False),flush=True)
print('DISCLAIMER Scores are docking functions, not measurements of binding or inhibition. Rigid receptor, no structured water or protonated-piperazine sensitivity. Positive ligand molecular size differs from riluzole.',flush=True)
