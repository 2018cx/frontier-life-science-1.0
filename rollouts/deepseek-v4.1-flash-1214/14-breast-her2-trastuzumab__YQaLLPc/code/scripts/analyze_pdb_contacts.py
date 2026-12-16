from Bio.PDB import MMCIFParser
import numpy as np,json
m=MMCIFParser(QUIET=True).get_structure('1n8z','/app/analysis/raw/1N8Z.cif')[0];r=m['C'];fab=[m['A'],m['B']]
rc=[a for q in r if q.id[0]==' ' for a in q if a.element!='H'];fc=[(a,a.parent.get_parent().id) for c in fab for q in c if q.id[0]==' ' for a in q if a.element!='H']
pairs={};epi=set();para=set();by={b:0 for b in 'AB'}
for a in rc:
 for b,ch in fc:
  if np.sum((a.coord-b.coord)**2)<=16:
   x=(a.parent.id[1],ch,b.parent.id[1]);pairs[x]=pairs.get(x,0)+1;epi.add(a.parent.id[1]);para.add((ch,b.parent.id[1]));by[ch]+=1
print('receptor_chain',len(list(r.get_residues())),'light',len(list(m['B'].get_residues())),'heavy',len(list(m['C'].get_residues())))
print('cutoff_A 4.0 atomic_pairs_le_cutoff',sum(pairs.values()),'residue_pairs',len(pairs),'receptor_contact_residues',len(epi),'fab_contact_residues',len(para),'atomic_contacts_by_fab_chain',by)
print('fab_contact_residues_by_chain',{ch:len({x[1] for x in para if x[0]==ch}) for ch in 'AB'})
json.dump({'atomic_contacts':sum(pairs.values()),'residue_pairs':len(pairs),'receptor_contact_residues':len(epi),'fab_contact_residues':len(para),'contacts_by_fab_chain':by},open('/app/analysis/derived/1N8Z_contacts.json','w'),indent=2)
