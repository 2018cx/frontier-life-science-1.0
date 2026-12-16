import sys,os,hashlib,time
sys.path.insert(0,'/app/analysis/scripts')
import dnsutil,requests
out='/app/analysis/data/structures';os.makedirs(out,exist_ok=True)
items={
'3OG7.cif':'https://files.rcsb.org/download/3OG7.cif',
'3OG7-sf.cif.gz':'https://files.rcsb.org/download/3OG7-sf.cif.gz',
'3OG7.pdb':'https://files.rcsb.org/download/3OG7.pdb',
'3og7_validation.xml':'https://www.ebi.ac.uk/pdbe/entry-files/download/3og7_validation.xml',
'4RZV.cif':'https://files.rcsb.org/download/4RZV.cif',
'4RZV-sf.cif.gz':'https://files.rcsb.org/download/4RZV-sf.cif.gz',
'4RZV.pdb':'https://files.rcsb.org/download/4RZV.pdb',
'4rzv_validation.xml':'https://www.ebi.ac.uk/pdbe/entry-files/download/4rzv_validation.xml',
'5HES.cif':'https://files.rcsb.org/download/5HES.cif',
'032.cif':'https://files.rcsb.org/ligands/download/032.cif',
'vemurafenib_pubchem_2d.sdf':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/42611257/record/SDF?record_type=2d',
'vemurafenib_pubchem_3d.sdf':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/42611257/record/SDF?record_type=3d',
'vemurafenib_pubchem_properties.json':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/42611257/property/Title,IUPACName,MolecularFormula,MolecularWeight,CanonicalSMILES,IsomericSMILES,InChI,InChIKey/JSON',
}
s=requests.Session()
for name,u in items.items():
 d=os.path.join(out,name)
 if not os.path.exists(d):
   for a in range(5):
    try:
     r=s.get(u,timeout=300);r.raise_for_status();open(d,'wb').write(r.content);break
    except Exception as e:
     print('retry',name,a,e);time.sleep(3)
 if not os.path.exists(d):
  print('FAILED',name);continue
 print(name,os.path.getsize(d),hashlib.sha256(open(d,'rb').read()).hexdigest())
