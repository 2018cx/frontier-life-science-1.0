from rdkit import Chem,DataStructs
from rdkit.Chem import rdFingerprintGenerator
import glob,os
mols={}
for f in glob.glob('/app/data/raw/pubchem_*_cid*.sdf'):
 name=os.path.basename(f).split('_cid')[0].replace('pubchem_','')
 m=Chem.SDMolSupplier(f,removeHs=False)[0];mols[name]=m
mgen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
fps={k:mgen.GetFingerprint(v) for k,v in mols.items()}
for a,b in [('allopurinol','hypoxanthine'),('oxypurinol','xanthine'),('allopurinol','oxypurinol'),('oxypurinol','uric_acid'),('allopurinol','xanthine')]:print(a,b,DataStructs.TanimotoSimilarity(fps[a],fps[b]))
