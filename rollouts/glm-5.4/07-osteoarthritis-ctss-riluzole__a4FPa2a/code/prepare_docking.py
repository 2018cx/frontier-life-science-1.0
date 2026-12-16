from pdbfixer import PDBFixer
from openmm.app import PDBFile
from pathlib import Path
import numpy as np
out=Path('/app/analysis/docking');out.mkdir(exist_ok=True)
lines=[l for l in open('/app/data/2HHN.pdb') if l.startswith('ATOM') and l[21]=='B']
(out/'2HHN_chainB.pdb').write_text(''.join(lines))
fixer=PDBFixer(filename=str(out/'2HHN_chainB.pdb'))
fixer.findMissingResidues();print('missing residues',fixer.missingResidues)
fixer.findNonstandardResidues();print('nonstandard',fixer.nonstandardResidues)
fixer.findMissingAtoms();print('missing atoms',len(fixer.missingAtoms),'missing terminals',len(fixer.missingTerminals))
# Do not model the unobserved termini: they are outside the pocket and adding them would be speculative.
fixer.missingResidues={}
fixer.findNonstandardResidues()
fixer.replaceNonstandardResidues()
fixer.findMissingAtoms()
fixer.addMissingAtoms()
fixer.addMissingHydrogens(pH=7.4)
PDBFile.writeFile(fixer.topology,fixer.positions,open(out/'receptor_fixed.pdb','w'),keepIds=True)
# Extract the measured inhibitor pose, including its covalent-bond records for conversion.
lig=[l for l in open('/app/data/2HHN.pdb') if l.startswith('HETATM') and l[17:20]=='GNQ' and l[21]=='B']
con=[l for l in open('/app/data/2HHN.pdb') if l.startswith('CONECT') and l.split()[1] in {x.split()[1] for x in lig}]
(out/'GNQ_crystal.pdb').write_text(''.join(lig+con))
xyz=np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in lig])
center=xyz.mean(0)
print('ligand atoms',len(lig),'center',center,'extent',np.ptp(xyz,axis=0))
np.save(out/'active_center.npy',center)
