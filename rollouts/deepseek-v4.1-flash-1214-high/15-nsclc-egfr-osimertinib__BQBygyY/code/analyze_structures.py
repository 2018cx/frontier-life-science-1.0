from Bio.PDB.MMCIFParser import MMCIFParser
import gzip, json, requests
parser=MMCIFParser(QUIET=True)
ids=['6JXT','6JWL','6JX0','4ZAU','6LUD']
out={}
for pid in ids:
 path=f'/app/analysis/raw/{pid}.cif.gz'
 with gzip.open(path,'rt') as f: st=parser.get_structure(pid,f)
 model=next(st.get_models()); prot=[]
 for chain in model:
  for res in chain:
   if res.id[0]==' ': prot.append((chain.id,res))
 cys=[(c,r) for c,r in prot if r.get_resname()=='CYS' and r.id[1]==797]
 ligs=[(c,r) for c in model for r in c if r.id[0].startswith('H_') and r.get_resname()=='YY3']
 scored=[]
 for c,r in ligs:
  la=[a for a in r.get_atoms() if a.element!='H']
  d=min(float(a-b) for a in la for cc,rr in cys for b in rr.get_atoms() if b.element!='H') if cys else 999
  scored.append((d,c,r,la))
 d,c,r,la=min(scored,key=lambda x:x[0])
 contacts=[]
 for pc,pr in prot:
  pa=[a for a in pr.get_atoms() if a.element!='H']
  mind=min(float(a-b) for a in la for b in pa)
  if mind<=4.0:contacts.append((mind,pc,pr.get_resname(),pr.id[1],str(pr.id[2]).strip()))
 contacts.sort()
 keyres={}
 for pos in [718,745,790,791,793,797,800,844,855,858,948]:
  names=sorted({pr.get_resname() for pc,pr in prot if pr.id[1]==pos})
  if names:keyres[str(pos)]=names
 meta=requests.get(f'https://data.rcsb.org/rest/v1/core/entry/{pid}',timeout=30).json()
 out[pid]={
  'title':meta['struct']['title'],
  'resolution_A':meta.get('rcsb_entry_info',{}).get('resolution_combined'),
  'selected_ligand':[c.id,str(r.id)],'cys797_SG_min_distance_A':round(d,3),
  'key_residues':keyres,
  'contacts_within_4A':[{'distance_A':round(x[0],3),'chain':x[1],'resname':x[2],'resseq':x[3],'icode':x[4]} for x in contacts]
 }
open('/app/analysis/structure_contacts.json','w').write(json.dumps(out,indent=2))
for pid,rec in out.items():
 print(pid,rec['resolution_A'],'Cys797-SG',rec['cys797_SG_min_distance_A'],'key',rec['key_residues'],'contacts',[(x['resname']+str(x['resseq']),x['distance_A']) for x in rec['contacts_within_4A'][:10]])
