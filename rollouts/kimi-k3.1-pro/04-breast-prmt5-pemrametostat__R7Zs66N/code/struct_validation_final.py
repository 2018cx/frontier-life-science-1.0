import gzip,xml.etree.ElementTree as ET,numpy as np,json
from Bio.PDB import MMCIFParser
p='/app/analysis/structure_9mgl/'
r=ET.parse(gzip.open(p+'9mgl_validation.xml.gz','rb')).getroot();print('STRUCT_ENTRY')
for k in ['pdbid','PDB-resolution','PDB-R','PDB-Rfree','DataCompleteness','numMillerIndices','bulk_solvent_b','bulk_solvent_a','percent-RSRZ-outliers','Fo_Fc_correlation']:print(k,r.find('Entry').attrib.get(k))
for e in r.iter('ModelledSubgroup'):
 if e.attrib.get('resname') in ['A1BLM','MTA'] or (e.attrib.get('chain')=='A' and e.attrib.get('resnum') in ['444','580']):print(e.attrib)
s=MMCIFParser(QUIET=True).get_structure('9mgl',p+'9MGL.cif');m=s[0]
lig=next(x for x in m['A'] if x.resname=='A1BLM');print('LIGATOMS',len(lig),'B_OCC',set(a.occupancy for a in lig),np.median([a.bfactor for a in lig]))
