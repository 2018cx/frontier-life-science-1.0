from Bio.PDB import PDBParser
from math import dist
import json
s=PDBParser(QUIET=True).get_structure('x','/app/analysis/3OG7.pdb')
model=s[0]
lig=[a for a in model.get_atoms() if a.get_parent().get_resname()=='032' and a.element!='H']
contacts={}
for a in model.get_atoms():
 p=a.get_parent(); rid=p.id
 if a.element in ('H',None) or p.get_resname()=='032' or p.id[0]!=' ': continue
 d=min(dist(a.coord,l.coord) for l in lig)
 if d<=4.0:
  k=(p.get_parent().id,rid[1],p.resname)
  if k not in contacts or d<contacts[k]: contacts[k]=d
out=[]
for (chain,num,name),d in sorted(contacts.items(),key=lambda x:(x[0][0],x[0][1])):
 out.append({'chain':chain,'resno':num,'resname':name,'min_A':round(float(d),2)})
mut=[]
for r in model['A']:
 if r.id[1] in [532,594,595,596,600,614]:
  mut.append({'resno':r.id[1],'resname':r.resname,'in_4A':any(x['chain']=='A' and x['resno']==r.id[1] for x in out)})
res={'ligand':'032','ligand_heavy_atoms':len(lig),'protein_contacts_4A':out,'n_contact_residues':len(out),'key_residues':mut,'V600_coordinate_present':any(r.id[1]==600 and r.id[0]==' ' for r in model['A'])}
json.dump(res,open('/app/analysis/pdb_contacts.json','w'),indent=2)
print(json.dumps(res,indent=2))
