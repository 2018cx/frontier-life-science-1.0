from Bio import SeqIO,Align
import csv,json
pdb=open('analysis/data/6JP5_alpha1S.fasta').read().splitlines()[1]
h=next(SeqIO.parse('analysis/data/Q13936.fasta','fasta'))
a=Align.PairwiseAligner();a.mode='local';a.match_score=2;a.mismatch_score=-1;a.open_gap_score=-10;a.extend_gap_score=-.5
al=a.align(pdb,str(h.seq))[0]
print('alignment columns',al.length)
coords=al.coordinates
maph={}
for k in range(coords.shape[1]-1):
 x0,x1=coords[0,k:k+2];y0,y1=coords[1,k:k+2]
 for delta in range(max(x1-x0,y1-y0)):
  rabbit_pos=x0+delta+1 if delta<x1-x0 else None
  human_pos=y0+delta+1 if delta<y1-y0 else None
  if rabbit_pos and human_pos:maph[rabbit_pos]=human_pos
rows=[]
for r in csv.DictReader(open('analysis/outputs/structural_contacts.tsv'),delimiter='\t'):
 if r['PDB']=='6JP5':
  p=int(r['residue_number']);q=maph.get(p)
  aa3_to_1={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
  r['human_CACNA1C_residue']=int(q) if q else None;r['aligned_amino_acid']=str(h.seq)[q-1] if q else None
  r['rabbit_oneletter']=aa3_to_1[r['amino_acid']]
  print(p,r['amino_acid'],'human',q,r['aligned_amino_acid'],'same',r['rabbit_oneletter']==r['aligned_amino_acid'])
  rows.append(r)
for cutoff in [4,5,6]:
 selected=[r for r in rows if float(r['min_heavy_atom_distance_A'])<=cutoff]
 print('within',cutoff,'identity',sum(r['rabbit_oneletter']==r['aligned_amino_acid'] for r in selected),'of',len(selected))
json.dump(rows,open('analysis/outputs/nifedipine_contact_alignment.json','w'),indent=2)
