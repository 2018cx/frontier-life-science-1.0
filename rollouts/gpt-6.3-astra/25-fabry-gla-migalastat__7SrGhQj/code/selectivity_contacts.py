import requests
from Bio.PDB import MMCIFParser
from Bio.PDB.Polypeptide import is_aa
from scipy.spatial.distance import cdist
for pid in ['3THD','4DO5','4UFM','6TSH']:
 t=requests.get(f'https://files.rcsb.org/download/{pid}.cif').content;open(f'analysis/{pid}.cif','wb').write(t)
 s=MMCIFParser(QUIET=True).get_structure(pid,f'analysis/{pid}.cif')[0]
 print('\n',pid)
 for c in s:
  for lig in [r for r in c if r.resname=='DGJ']:
   lat=[a for a in lig if a.element not in ['H','D']]
   for ch in s:
    aa=[a for r in ch if is_aa(r,standard=True) for a in r if a.element not in ['H','D']]
    if not aa:continue
    ds=cdist([a.coord for a in aa],[a.coord for a in lat]);res={}
    for i,a in enumerate(aa):
     d=ds[i].min()
     if d<4.1:res[(a.parent.id[1],a.parent.resname)]=min(d,res.get((a.parent.id[1],a.parent.resname),9))
    if res:print('chain',c.id,'lig',lig.id[1],'protein',ch.id,'min',round(ds.min(),2),'contact residues',sorted((k[0],k[1],round(v,1)) for k,v in res.items()))
