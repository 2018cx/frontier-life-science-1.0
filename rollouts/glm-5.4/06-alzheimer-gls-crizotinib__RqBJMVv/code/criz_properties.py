# Physicochemical descriptors of crizotinib from the PubChem 3D structure (RDKit) and CNS-MPO-type desirability (Wager et al. rules)
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors, Lipinski
m=Chem.MolFromMolFile('/app/analysis/docking/lig/crizotinib_11626560.sdf',removeHs=False)
mw=Descriptors.MolWt(m); clogp=Crippen.MolLogP(m); tpsa=rdMolDescriptors.CalcTPSA(m); hbd=Lipinski.NumHDonors(m); hba=Lipinski.NumHAcceptors(m)
rot=rdMolDescriptors.CalcNumRotatableBonds(m); arom=rdMolDescriptors.CalcNumAromaticRings(m)
# most basic centre: 4-aminopiperidine N -> estimate with a simple Hammett/Gasteiger-free approach is not available in RDKit; flag as not computed
def des(x,lo,hi,higher_better=True):
    return 1.0 if (x<=lo if higher_better else x>=hi) else (0.0 if (x>=hi if higher_better else x<=lo) else (hi-x)/(hi-lo))
cmpo=dict(ClogP=des(clogp,3,5),HBD=des(hbd,0.5,3.5),MW=des(mw,360,500),TPSA=des(tpsa,40,120),HBA=des(hba,2,10))
print(dict(MW=round(mw,1),ClogP=round(clogp,2),TPSA=round(tpsa,1),HBD=hbd,HBA=hba,rotatable_bonds=rot,aromatic_rings=arom,formula=rdMolDescriptors.CalcMolFormula(m)))
print('CNS-MPO component scores (pKa term not computed):',cmpo,'| partial sum (of 5):',round(sum(cmpo.values()),2))
