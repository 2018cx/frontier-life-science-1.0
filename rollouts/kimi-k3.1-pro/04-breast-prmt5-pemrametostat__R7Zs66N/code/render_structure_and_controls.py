from pathlib import Path
from Bio.PDB import MMCIFParser
import xml.etree.ElementTree as ET,gzip
root=Path('/app/analysis/structure_9mgl')
s=MMCIFParser(QUIET=True).get_structure('9mgl',root/'9MGL.cif');m=s[0]
import numpy as np
for lig in [r for c in m for r in c if r.resname=='A1BLM']:
 print('LIGAND_ATOM_B',np.median([a.bfactor for a in lig]),np.min([a.bfactor for a in lig]),np.max([a.bfactor for a in lig]))
 print('OCCUPANCIES',sorted(set(a.occupancy for a in lig)))
for res in ['GLU444','PHE580','PHE577','SER578','GLN309','TRP579','PHE327','ASP330']:
 print(res,[(a.name,float(a.bfactor)) for a in m['A'][int(res[3:])]])
# Compare density fit with pocket neighboring side chains (not rankings without reference)
r=ET.parse(gzip.open(root/'9mgl_validation.xml.gz','rb')).getroot()
for e in r.iter('ModelledSubgroup'):
 if (e.attrib.get('chain'),e.attrib.get('resnum'),e.attrib.get('resname')) in [('A','444','GLU'),('A','580','PHE'),('A','577','PHE'),('A','578','SER'),('A','309','GLN'),('A','579','TRP')]:print('NEIGHBOR_DENSITY',dict(e.attrib))
