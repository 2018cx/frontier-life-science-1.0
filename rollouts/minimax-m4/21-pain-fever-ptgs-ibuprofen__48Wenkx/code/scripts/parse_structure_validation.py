import gzip,glob,xml.etree.ElementTree as ET,pandas as pd,os
rows=[]
for f in sorted(glob.glob('/app/analysis/raw/*_validation.xml.gz')):
 root=ET.parse(gzip.open(f)).getroot()
 pdb=os.path.basename(f).split('_')[0].upper()
 for x in root.iter('ModelledSubgroup'):
  if x.attrib.get('resname')=='IBP':
   keep=['chain','resnum','avgoccu','owab','NatomsEDS','rscc','rsr','EDIAm','OPIA','mogul_bonds_rmsz','mogul_angles_rmsz']
   rows.append({'pdb':pdb,**{k:x.attrib.get(k) for k in keep}})
df=pd.DataFrame(rows)
for c in df.columns:
 if c not in ('pdb','chain'): df[c]=pd.to_numeric(df[c],errors='coerce')
df.to_csv('/app/analysis/out/structure_ligand_density_validation.csv',index=False)
print(df.to_string(index=False,float_format=lambda x:f'{x:.4g}'))
