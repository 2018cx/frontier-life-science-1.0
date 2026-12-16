import json,re,sys
from rdkit import Chem
from rdkit.Chem import rdMolAlign
sys.path.insert(0,'/app/analysis/scripts')
import pose_rmsd
P='/app/analysis/structures/'
prop=json.load(open('/app/analysis/drug/cid71488522_properties.json'))['PropertyTable']['Properties'][0]
cvl=Chem.SDMolSupplier('/app/analysis/drug/cid71488522_3d.sdf',removeHs=False)[0]
ref=pose_rmsd.min_sym_rmsd(P+'5DS3.pdb','09L',P+'09L_docked.sdf')[0]
cv1=Chem.SDMolSupplier(P+'CVL218_5DS3_s42.sdf',removeHs=False)[0]
cv2=Chem.SDMolSupplier(P+'CVL218_5DS3_s43.sdf',removeHs=False)[0]
cross=rdMolAlign.GetBestRMS(Chem.RemoveHs(cv1),Chem.RemoveHs(cv2))
def top(p):
 return float(re.findall(r'^\s*1\s+(-?\d+\.\d+)',open(p).read(),re.M)[0])
out={'identity':{'name':'CVL218 / mefuparib free base','cid':prop['CID'],'formula':prop['MolecularFormula'],
                 'mw':float(prop['MolecularWeight']),'inchikey':prop['InChIKey'],
                 'verification_inchikey':Chem.MolToInchiKey(cvl)},
     'docking':{'structure':'5DS3','resolution_A':2.60,'native_redock_top_RMSD_A':round(ref,3),
                'native_redock_top_score':top(P+'09L_dock.log'),
                'CVL_seed42_top_score':top(P+'CVL218_5DS3_s42.log'),
                'CVL_seed43_top_score':top(P+'CVL218_5DS3_s43.log'),
                'CVL_cross_seed_top_RMSD_A':round(cross,3),
                'seed42_interactions':json.load(open(P+'CVL218_5DS3_s42_interactions.json')),
                'seed43_interactions':json.load(open(P+'CVL218_5DS3_s43_interactions.json'))}}
print(json.dumps(out,indent=2))
