#!/usr/bin/env python3
from Bio.PDB import PDBParser
from Bio import SeqIO
from Bio.Align import PairwiseAligner
import json,csv,os,re,collections
base='/app/data/raw/pdb'; up=SeqIO.read('/app/data/raw/uniprot_fasta.txt','fasta')
aligner=PairwiseAligner(); aligner.mode='global'; aligner.match_score=2; aligner.mismatch_score=-1; aligner.open_gap_score=-5; aligner.extend_gap_score=-1
parser=PDBParser(QUIET=True)
aa3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
out=[]
for sid in ['9WDQ','9WDR','9WDT','9WDO','9VXP','9WEZ','8XFD','14CK']:
 s=parser.get_structure(sid,f'{base}/{sid}.pdb'); model=next(iter(s))
 for c in model:
  aa=[r for r in c if r.id[0].strip()=='']
  if not aa: continue
  seq=''.join(aa3.get(r.resname.strip(),'X') for r in aa)
  al=aligner.align(str(up.seq),seq)[0]
  q2t={}
  for (qs,qe),(ts,te) in zip(*al.aligned):
   for i in range(qe-qs): q2t[qs+i+1]=ts+i+1
  t2q={t:q for q,t in q2t.items()}
  for idx,r in enumerate(aa,1):
   q=t2q.get(idx)
   out.append({'entry':sid,'chain':c.id,'pdb_resid':r.id[1],'pdb_resname':r.resname.strip(),'pdb_index':idx,'uniprot_pos':q,'uniprot_aa':str(up.seq)[q-1] if q else None})
  print(sid,c.id,'aligned',len(q2t),'pdb aa',len(aa),'identity',sum(1 for q,t in q2t.items() if str(up.seq)[q-1]==seq[t-1])/len(q2t))
with open('/app/analysis/tables/pdb_residue_mapping.tsv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(out[0].keys()),delimiter='\t'); w.writeheader(); w.writerows(out)
contacts=json.load(open('/app/data/raw/pdb_mitapivat_contacts.json'))
mapd={(x['entry'],x['chain'],int(x['pdb_resid'])):x for x in out}
rows=[]
for c in contacts:
 for tok in c['residues'].split(';'):
  if not tok: continue
  m=re.match(r'([^:]+):([A-Z]{3})(\d+)',tok); chain,res,ri=m.group(1),m.group(2),int(m.group(3)); x=mapd.get((c['entry'],chain,ri))
  rows.append({'entry':c['entry'],'ligand_chain':c['chain'],'contact_chain':chain,'pdb_resname':res,'pdb_resid':ri,'uniprot_pos':x['uniprot_pos'] if x else None,'uniprot_aa':x['uniprot_aa'] if x else None})
with open('/app/analysis/tables/pdb_contact_residue_mapping.tsv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0].keys()),delimiter='\t'); w.writeheader(); w.writerows(rows)
print('mapped contact uniprot positions')
for k,n in collections.Counter((r['uniprot_pos'],r['uniprot_aa']) for r in rows).most_common(40): print(k,n)
