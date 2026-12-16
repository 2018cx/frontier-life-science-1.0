# Build 3D ligands (PubChem) and convert to PDBQT with Meeko
import subprocess, json, urllib.request, os, sys
from rdkit import Chem
from rdkit.Chem import AllChem
os.environ['PATH']=os.path.expanduser('~/.local/bin')+':'+os.environ['PATH']
names={'crizotinib':11626560}
# resolve names -> CIDs via PubChem name lookup
for n in ['BPTES','telaglenastat','6-diazo-5-oxo-L-norleucine','compound 968','ceritinib','capmatinib']:
    u=f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{urllib.parse.quote(n)}/cids/JSON'
    try:
        r=json.load(urllib.request.urlopen(u,timeout=30)); names[n]=r['IdentifierList']['CID'][0]
    except Exception as e: print('lookup failed',n,e)
print(json.dumps(names))
os.makedirs('lig',exist_ok=True)
for n,cid in names.items():
    u=f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/SDF?record_type=3d'
    fn=f'lig/{n.replace(" ","_")}_{cid}.sdf'
    if not os.path.exists(fn):
        data=urllib.request.urlopen(u,timeout=60).read(); open(fn,'wb').write(data)
    m=Chem.MolFromMolFile(fn,removeHs=False)
    if m is None: print('parse fail',n); continue
    Chem.AssignStereochemistryFrom3D(m)
    props=Chem.MolFromMolFile(fn,removeHs=False).GetPropsAsDict()
    print(n,cid,m.GetNumAtoms(),'MW',round(AllChem.CalcExactMolWt(m),1),'formula',Chem.rdMolDescriptors.CalcMolFormula(m), '| title:',m.GetProp('_Name') if m.HasProp('_Name') else '')
    subprocess.run(['mk_prepare_ligand.py','-i',fn,'-o',f'lig/{n.replace(" ","_")}.pdbqt'],check=True,capture_output=True)
