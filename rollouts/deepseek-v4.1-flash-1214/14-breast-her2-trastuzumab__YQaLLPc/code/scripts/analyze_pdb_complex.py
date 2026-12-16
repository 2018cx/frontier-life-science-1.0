from Bio.PDB import MMCIFParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.PDB.Structure import Structure
import numpy as np,json
path='/app/analysis/raw/1N8Z.cif';s=MMCIFParser(QUIET=True).get_structure('1n8z',path);model=s[0]
# 1N8Z entities: A receptor, B light, C heavy (from mmCIF entity descriptions)
rec=model['C'];fab=[model['A'],model['B']]
def atoms(chain):return [a for r in chain if r.id[0]==' ' for a in r if a.element!='H']
def dist(a,b):return float(np.linalg.norm(a.coord-b.coord))
contacts={};epi={};para={}
fa=[a for c in fab for a in atoms(c)]
for ar in atoms(rec):
 for af in fa:
  if np.sum((ar.coord-af.coord)**2)<=16.0: # 4 A
   key=(ar.parent.id[1],af.parent.id[1]);contacts[key]=contacts.get(key,0)+1
   rr=ar.parent.id;fr=af.parent.id
   epi[rr]=(ar.parent.resname,int(ar.parent.id[1]),epi.get(rr,[ar.parent.resname,int(ar.parent.id[1]),0])[2]+1)
   para[fr]=(af.parent.resname,int(af.parent.id[1]),para.get(fr,[af.parent.resname,int(af.parent.id[1]),0])[2]+1)
print('chains',[(c.id,len(list(c.get_residues())),len(atoms(c))) for c in [rec]+fab])
print('heavy-atom cutoff_A',4.0,'unique_atomic_contacts',sum(contacts.values()),'ordered_residue_pairs',len(contacts),'receptor_residues',len(epi),'fab_residues',len(para))
print('receptor top contacts',sorted([(v[0],v[1],v[2]) for k,v in epi.items()],key=lambda z:-z[2])[:20])
print('fab top contacts',sorted([(v[0],v[1],v[2]) for k,v in para.items()],key=lambda z:-z[2])[:20])
# separate structures for SASA
def clone(chains,name):
 keep={c.id for c in chains}; st2=MMCIFParser(QUIET=True).get_structure(name,path);m=st2[0]
 for c in list(m):
  if c.id not in keep:m.detach_child(c.id)
 return st2
stc=ShrakeRupley(probe_radius=1.4,n_points=960);stc.compute(model,level='C');comps={c.id:c.sasa for c in model}
recst=clone([rec],'r');fabst=clone(fab,'f');free_r=ShrakeRupley(probe_radius=1.4,n_points=960).compute(recst,level='C') or recst[0][rec.id].sasa
free_f=ShrakeRupley(probe_radius=1.4,n_points=960).compute(fabst,level='C') or sum(c.sasa for c in fabst[0])
complex_r=comps['C'];complex_f=comps['A']+comps['B'];buried=free_r+free_f-complex_r-complex_f
print('SASA_A2 free_receptor complex_receptor free_fab complex_fab buried_total',free_r,complex_r,free_f,complex_f,buried)
# Sequence/interface identity
for c in [rec]+fab:
 seq=''.join(r.resname for r in c if r.id[0]==' ');print('chain',c.id,'residue_count',len(seq),'first_last',seq[:15],seq[-15:])
json.dump({'receptor_epitope':[(v[0],v[1],v[2]) for k,v in epi.items()],'fab_paratope':[(v[0],v[1],v[2]) for k,v in para.items()],'buried_total_A2':buried},open('/app/analysis/derived/1N8Z_interface.json','w'),indent=2)
