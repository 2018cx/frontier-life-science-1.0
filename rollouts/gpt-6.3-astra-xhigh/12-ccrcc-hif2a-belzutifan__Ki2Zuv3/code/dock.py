"""Blind to orientation: small-molecule inputs generated anew from the CCD isomeric SMILES.
Local pocket search. Run in two stages: prepare and run. Logs + output for each seed saved."""
from coords import *
import sys, subprocess, os, shutil, concurrent.futures as cf, json
from rdkit.Chem import AllChem
from meeko import ResidueChemTemplates, MoleculePreparation,Polymer,PDBQTWriterLegacy
root=base/'docking';root.mkdir(exist_ok=True)
seeds=[197,643,1217]

def receptor(p):
    ch,co=pairs[p]
    clean=gemmi.Structure(); clean.add_model(gemmi.Model('1')); clean[0].add_chain(gemmi.Chain(ch))
    for r in domain(p).values(): clean[0][ch].add_residue(r)
    pdb=clean.make_minimal_pdb()
    (root/(p+'.pdb')).write_text(pdb)
    polymer=Polymer.from_pdb_string(pdb,ResidueChemTemplates.create_from_defaults(),MoleculePreparation(),allow_bad_res=True)
    rigid,flex=PDBQTWriterLegacy.write_from_polymer(polymer); assert not flex
    (root/(p+'.pdbqt')).write_text(rigid)
    kept={int(t[22:26]) for t in rigid.splitlines() if t.startswith('ATOM')}
    print(p, 'residues included',len(kept),'skipped',sorted(set(domain(p))-kept), 'receptor H293:', [t[12:16].strip() for t in rigid.splitlines() if t.startswith('ATOM') and int(t[22:26])==293])
    assert len(kept)>95

def drug(c):
    smi=next(text(v) for kind,prog,v in cif(c).find('_pdbx_chem_comp_descriptor.',['type','program','descriptor']) if kind=='SMILES_CANONICAL' and text(prog)=='CACTVS')
    m=Chem.AddHs(Chem.MolFromSmiles(smi));assert Chem.MolToInchiKey(m)==Chem.MolToInchiKey(ccd_mol(c))
    par=AllChem.ETKDGv3();par.randomSeed=341
    assert AllChem.EmbedMolecule(m,par)==0
    status=AllChem.MMFFOptimizeMolecule(m,maxIters=1000);assert status==0
    print(c, smi, 'MMFF status', status)
    Chem.MolToMolFile(m,str(root/(c+'.mol')))
    prep=MoleculePreparation(); setup,=prep.prepare(m);s,ok,err=PDBQTWriterLegacy.write_string(setup,add_index_map=True);assert ok,err
    (root/(c+'.pdbqt')).write_text(s)

def prepare():
    ctr={}
    for c in ['72Q','79A','86D']:drug(c)
    for p,(ch,co) in pairs.items():
        receptor(p)
        center=xyz(ligand(p)).mean(axis=0) if co else fit('5tbm',p)[2](xyz(ligand('5tbm')).mean(axis=0))
        ctr[p]=list(center.round(3));print(p,'center',center)
    (root/'centers.json').write_text(json.dumps(ctr,indent=2))

def run(job):
    p,c,seed=job
    centers=json.loads((root/'centers.json').read_text());env=dict(os.environ)
    binary=shutil.which('vina')
    if not binary:
        binary=str(base/'vina_local/usr/bin/vina');env['LD_LIBRARY_PATH']=str(base/'vina_local/usr/lib/aarch64-linux-gnu')
    tag=f'{p}_{c}_{seed}';path=root/(tag+'.pdbqt')
    params=[binary,'--receptor',p+'.pdbqt','--ligand',c+'.pdbqt','--seed',str(seed),'--cpu','1','--exhaustiveness','16','--num_modes','10','--energy_range','6','--out',path.name]
    for axis,center in zip('xyz',centers[p]):params.extend(['--center_'+axis,str(center),'--size_'+axis,'20'])
    with (root/(tag+'.log')).open('w') as f:
        print(*params,file=f,flush=True)
        subprocess.run(params,cwd=root,env=env,stdout=f,stderr=subprocess.STDOUT,check=True)
    print(tag,[t for t in path.read_text().splitlines() if t.startswith('REMARK VINA RESULT')][0],flush=True)

if __name__=='__main__':
    if 'prepare' in sys.argv:prepare()
    if 'run' in sys.argv:
        jobs=[(p,compound,seed) for seed in seeds for p,(ch,ref) in pairs.items() for compound in ([ref,'72Q'] if ref and ref!='72Q' else ['72Q'])]
        with cf.ThreadPoolExecutor(2) as pool:list(pool.map(run,jobs))
