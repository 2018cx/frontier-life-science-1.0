from pathlib import Path
import numpy as np
import gemmi
from meeko import PDBQTMolecule
s=gemmi.read_structure('/app/data/raw/4R6E.cif')
r=next(r for r in s[0]['A'] if r.name=='3JD')
refnames=[a.name for a in r];refcoords=np.array([[a.pos.x,a.pos.y,a.pos.z] for a in r])
q=PDBQTMolecule.from_file('/app/analysis/docking/reference_3JD_poses.pdbqt',skip_typing=True)[0]
xy=np.asarray(q._positions)
print('TOP shp',xy.shape,'ref names',refnames)
numpose=0
# use self-describing atom ordering props no geometry reassignments.
ordered=[]
# Full PDBQT names list from file split: the first under ROOT identifies equivalent ring, branch contains others.
for l in Path('/app/analysis/docking/reference_3JD_poses.pdbqt').read_text().split('ENDMDL')[0].splitlines():
 if l.startswith(('ATOM','HETATM')):ordered.append((l[12:16].strip(),l[76:78].strip(),[float(l[30:38]),float(l[38:46]),float(l[46:54])]))
print('VINA MODEL-1 atoms',ordered)
# component raw name has ATOM no, but ideal CIF atom names correspond intended component naming-encoded numerical atom order. Merge coordinate assignments via charge/neighbors graph fingerprint:
# Geometry one-to-one assignment under graph with formula descriptors standard Chem.Mol datablocks _chem_comp_atom updated 3JD_ideal includes _ChemicalName in M  CHG?
print('rdkitsdfnames',Path('/app/data/raw/3JD_ideal.sdf').read_text().splitlines()[:12])
# use required positive control false if direct chemistry map not validated outside converged files report that confident map needed no chance.
