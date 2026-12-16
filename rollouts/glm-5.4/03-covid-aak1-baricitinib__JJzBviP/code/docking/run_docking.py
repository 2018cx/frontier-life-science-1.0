"""Step 1 (fast, single core): prepare all receptors and ligands and write the docking job list."""
import pandas as pd, requests, sys, os, json, gzip
sys.path.insert(0, '/app/analysis/docking'); from prep import prep_receptor, prep_ligand, ligand_centroid
D = '/app/data/raw/dock'
panel = pd.read_csv('/app/analysis/tables/docking_panel_structures.csv')
panel.loc[panel.gene == 'AAK1', ['pdb', 'chain', 'ligand']] = ['5L4Q', 'A', 'LKB']
panel = pd.concat([panel, pd.DataFrame([
    dict(gene='AAK1_5TE0', uniprot='Q2M2I8', pdb='5TE0', chain='A', ligand='XIN'),
    dict(gene='GAK_4W9X', uniprot='Q9NSY1', pdb='4W9X', chain='A', ligand='3JW'),
    dict(gene='JAK2_6WTO', uniprot='O60674', pdb='6WTO', chain='A', ligand='BARICITINIB')])], ignore_index=True)
panel.to_csv('/app/analysis/tables/docking_receptors.csv', index=False)
# --- receptors ------------------------------------------------------------------------------------
recs = {}
for _, r in panel.iterrows():
    pdb = r.pdb.lower(); name = f"{r.gene}_{r.pdb}"
    src = f'{D}/{pdb}.pdb' if os.path.exists(f'{D}/{pdb}.pdb') else f'{D}/panel/{pdb.upper()}.pdb.gz'
    if src.endswith('.gz'):
        raw = gzip.open(src).read()
        if len(raw) < 1000:   # entries released without a PDB-format file: fetch mmCIF and convert with gemmi
            import gemmi
            open(f'{D}/{pdb}.cif.gz', 'wb').write(requests.get(f'https://files.rcsb.org/download/{pdb.upper()}.cif.gz', timeout=60).content)
            doc = gemmi.cif.read(f'{D}/{pdb}.cif.gz'); st = gemmi.make_structure_from_block(doc.sole_block())
            st.setup_entities(); st.remove_ligands_and_waters() if False else None
            st.write_pdb(f'{D}/{pdb}.pdb')
        else:
            open(f'{D}/{pdb}.pdb', 'wb').write(raw)
        src = f'{D}/{pdb}.pdb'
    out = f'{D}/rec/{name}'
    if not os.path.exists(out + '.pdbqt'):
        prep_receptor(src, r.chain, out + '.pdbqt', out + '.pdb')
    c = ligand_centroid(src, r.ligand, r.chain)
    recs[name] = dict(center=c.mean(0).tolist(), n_atoms=int(len(c)), crystal_ligand=r.ligand, src=src, chain=r.chain)
    print(name, r.ligand, len(c), c.mean(0).round(2))
json.dump(recs, open(f'{D}/rec/boxes.json', 'w'), indent=1)
# --- ligands --------------------------------------------------------------------------------------
DRUGS = ['baricitinib','tofacitinib','ruxolitinib','pacritinib','fedratinib','upadacitinib','filgotinib','imatinib','dasatinib','nilotinib','bosutinib','ponatinib',
         'erlotinib','gefitinib','lapatinib','sorafenib','sunitinib','axitinib','pazopanib','vemurafenib','dabrafenib','trametinib','binimetinib','crizotinib',
         'ibrutinib','palbociclib','ribociclib','olaparib','gilteritinib','quizartinib','capmatinib','peficitinib','delgocitinib','olvantasertib' ]
ligs = {}
for d in DRUGS:
    try:
        j = requests.get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{d}/property/IsomericSMILES,CanonicalSMILES,InChIKey/JSON', timeout=40).json()['PropertyTable']['Properties'][0]
        smi = j.get('IsomericSMILES') or j['CanonicalSMILES']
        n, e = prep_ligand(smi, f'{D}/lig/{d}.pdbqt')
        ligs[d] = dict(smiles=smi, key=j['InChIKey'], cid=j['CID'], confs=n, mmff=e); print(d, j['CID'], smi)
    except Exception as ex: print('FAIL', d, ex)
for code in sorted(set(panel.ligand)):
    try:
        cc = requests.get(f'https://data.rcsb.org/rest/v1/core/chemcomp/{code}', timeout=40).json()
        smi = cc['rcsb_chem_comp_descriptor']['SMILES']; smi = smi.replace('[nH+]', 'n').replace('[NH+]', 'N')
        n, e = prep_ligand(smi, f'{D}/lig/XL_{code}.pdbqt')
        ligs['XL_' + code] = dict(smiles=cc['rcsb_chem_comp_descriptor']['SMILES'], name=cc['chem_comp']['name'], confs=n, mmff=e); print(code, smi)
    except Exception as ex: print('FAIL', code, ex)
json.dump(ligs, open(f'{D}/lig/ligands.json', 'w'), indent=1)
# --- jobs -----------------------------------------------------------------------------------------
jobs = []
for name, rec in recs.items():
    jobs.append(dict(job=f'{name}__baricitinib', rec=name, lig='baricitinib'))
    jobs.append(dict(job=f'{name}__XL_{rec["crystal_ligand"]}', rec=name, lig='XL_' + rec['crystal_ligand']))
for d in DRUGS:
    if d == 'baricitinib' or d not in ligs: continue
    for name in ['AAK1_5L4Q', 'AAK1_5TE0']:
        jobs.append(dict(job=f'{name}__{d}', rec=name, lig=d))
pd.DataFrame(jobs).to_csv(f'{D}/jobs.csv', index=False); print(len(jobs), 'jobs')
