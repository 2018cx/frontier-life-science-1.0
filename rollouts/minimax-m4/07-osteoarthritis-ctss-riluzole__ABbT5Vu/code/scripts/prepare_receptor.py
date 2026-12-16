import sys
from pdbfixer import PDBFixer
from openmm.app import PDBFile
src,dst=sys.argv[1],sys.argv[2]
fixer=PDBFixer(filename=src)
print('chains',list(fixer.topology.chains()),'atoms',sum(1 for _ in fixer.topology.atoms()),'residues',sum(1 for _ in fixer.topology.residues()))
fixer.findMissingResidues(); print('missing residues',fixer.missingResidues)
# Do not invent absent loops; reconstruct only missing atoms in observed residues.
fixer.missingResidues={}
fixer.findNonstandardResidues(); print('nonstandard',fixer.nonstandardResidues)
fixer.findMissingAtoms(); print('missing atoms residues',len(fixer.missingAtoms),'missing terminals',fixer.missingTerminals)
fixer.addMissingAtoms()
fixer.addMissingHydrogens(6.5)
with open(dst,'w') as f: PDBFile.writeFile(fixer.topology,fixer.positions,f,keepIds=True)
print('written',dst,'atoms',sum(1 for _ in fixer.topology.atoms()))
