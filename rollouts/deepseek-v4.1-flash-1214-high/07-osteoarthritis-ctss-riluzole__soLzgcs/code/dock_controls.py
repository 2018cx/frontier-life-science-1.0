# Prepare 50 property-matched decoys + known controls/other ligands and dock with same settings
import requests, pandas as pd, numpy as np, subprocess, os, json
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors
from pathlib import Path
O=Path('/app/analysis/docking'); L=Path('/app/data/drug')
# For decoys: extract Lipinski-like decoys from PubChem sampled with formula/weight constraints unavailable, use ChEMBL/PubChem search by SMILES? Generate random organic molecules seeded from ChEMBL submissions isn't clean.
# Use PubChem PUG similarity to riluzole is at most 50, then property filter in RDKit and filter structurally different/related. But similarity search returns nearest analogs (potential actives) not good decoys. Use PubChem fastidentity/ fastsimilarity_2d cid 5070, threshold 90+ to find close structural analogs to test specificity.
# First close structural analogs (>=85% Tanimoto) as structural series controls
url='https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/fastsimilarity_2d/cid/5070/cids/JSON?Threshold=85&MaxRecords=50'
r=requests.get(url,timeout=60);print('analogs',r.status_code,r.text[:200]); print(r.text[:3000])
