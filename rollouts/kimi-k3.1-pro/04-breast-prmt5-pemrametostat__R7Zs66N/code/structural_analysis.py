import numpy as np,pandas as pd,requests,pathlib,json
from Bio.PDB import MMCIFParser
from rdkit import Chem
root=pathlib.Path('/app/analysis/structure_9mgl')
s=MMCIFParser(QUIET=True).get_structure('9mgl',root/'9MGL.cif');m=s[0]
lig=[r for c in m for r in c if r.resname=='A1BLM'][0]
heavy=[a for a in lig if a.element!='H']
contacts=[]
for c in m:
 for r in c:
  if r==lig or r.id[0]=='W':continue
  for at in r:
   if at.element=='H':continue
   dmin=1e6
   for la in heavy:dmin=min(dmin,np.linalg.norm(at.coord-la.coord))
   if dmin<6:contacts.append({'chain':c.id,'residue':r.resname,'resnum':r.id[1],'atom':at.name,'min_distance_A':dmin,'contact_under_4A':dmin<4})
contact=pd.DataFrame(contacts)
assert not np.any(np.isnan([lig.center_of_mass()]))
contact.to_csv(root/'contacts_under_6A.csv',index=False)
print('MODEL',len(list(s)),'LIGAND',lig.resname,lig.id,'total_atoms',len(lig),'heavy_atoms',len(heavy),'occupancy',sorted(set(float(a.occupancy) for a in lig)))
print('CONTACTS',contact.groupby(['chain','resnum','residue']).min_distance_A.min().sort_values().head(30).to_string())
print('NUMBER4',contact.query('contact_under_4A').shape[0],contact.query('contact_under_4A').resnum.nunique())
print('MTA_MIN_OVER_ATOMS',min(np.linalg.norm(la.coord-ra.coord) for la in lig for ra in m['A'][('H_MTA',702,' ')]))
# explicit per-residue hydrogen-bond candidates, including MTA interactions
polar=[a for a in lig if a.element in ['O','N']]
hb=[]
for a in polar:
 for c in m:
  for r in c:
   if r==lig or r.id[0]=='W':continue
   for b in r:
    if b.element in ['O','N']:
     d=np.linalg.norm(a.coord-b.coord)
     if d<3.8:hb.append({'ligand_atom':a.name,'chain':c.id,'residue':r.resname,'resnum':r.id[1],'acceptor_donor_atom':b.name,'heavy_atom_distance_A':d})
pd.DataFrame(hb).sort_values('heavy_atom_distance_A').to_csv(root/'polar_contacts_under_3p8A.csv',index=False)
print('POLAR',pd.DataFrame(hb).sort_values('heavy_atom_distance_A').to_string(index=False))
# use the validated XML report and raw structure-factor observations
import gzip,xml.etree.ElementTree as ET
r=ET.parse(gzip.open(root/'9mgl_validation.xml.gz','rb')).getroot();entry=r.find('Entry');report={}
for e in r.iter('ModelledSubgroup'):
 if e.attrib.get('resname') in ['A1BLM','MTA']:report[e.attrib['resname']]=e.attrib
sf=pd.read_csv(gzip.open(root/'9MGL-sf.cif.gz','rt'),comment='#',sep=r'\s+',skiprows=32,header=None,names=['crystal_id','wavelength_id','scale_group_code','h','k','l','status','rfree','F','sigma','A','B','C','D','FWT','PHWT','DELFWT','DELPHWT'])
# pandas thinks # comment blocks plus line heading are rows: use known count after this first inspection
print('RAW_SF_HEAD',sf.head())
# atom-level CIF graph comparison vs PubChem and plain label
text=(root/'A1BLM.cif').read_text();print('COMPONENT_HEADER',text[:3900])
print('REPORT',json.dumps(report,indent=2))
(root/'validation_extract.json').write_text(json.dumps({'entry':entry.attrib,'ligands':report},indent=2))
