import json,re,gzip
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
from Bio import pairwise2
# Parse GenBank protein records and annotations
text=open('/app/analysis/raw/ncbi_lanadelumab_gp_all.txt').read()
blocks=re.split(r'\n//\n',text)
recs={}
for b in blocks:
 m=re.search(r'^LOCUS\s+(\S+)\s+(\d+) aa',b,re.M)
 if not m: continue
 note=re.search(r'/note="(lanadelumab[^"]+)"',b)
 origin=re.search(r'ORIGIN\s+(.*)',b,re.S)
 seq=''.join(re.findall(r'[a-z]+',origin.group(1))).upper() if origin else ''
 recs[m.group(1)]={'length':int(m.group(2)),'note':note.group(1) if note else '', 'seq':seq}
print('NCBI annotated sequences:')
for k,v in recs.items(): print(k,v['length'],v['note'],v['seq'])
# Get PDB entity sequences from mmCIF field via Bio Python parser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
for pdb in ['4OGY','4PUB']:
 cc=MMCIF2Dict(gzip.open(f'/app/analysis/raw/pdb/{pdb}.cif.gz','rt'))
 fields=cc['_entity_poly.pdbx_seq_one_letter_code_can']; ids=cc['_entity_poly.entity_id']; strands=cc['_entity_poly.pdbx_strand_id']
 print('\n',pdb)
 for ent,seq,st in zip(ids,fields,strands):
  seq=''.join(seq.split())
  print('entity',ent,st,len(seq))
# Verify NCBI annotated variable regions are exact prefixes of PDB entity sequences
allrecs={x['seq']:{'note':x['note'],'accession':k} for k,x in recs.items()}
for pdb in ['4OGY','4PUB']:
 cc=MMCIF2Dict(gzip.open(f'/app/analysis/raw/pdb/{pdb}.cif.gz','rt'))
 seqs=[''.join(s.split()) for s in cc['_entity_poly.pdbx_seq_one_letter_code_can']]
 print('\nIDENTITY',pdb)
 for seq in seqs:
  for v,meta in allrecs.items():
   if 'V region' in meta['note'] and seq.startswith(v):
    print(meta['accession'],meta['note'],'is exact prefix',len(v),'of',len(seq))
# Find annotated CDR offsets inside variable-region sequences
print('\nCDR POSITIONS (1-based within V region)')
hv=[v for v in allrecs if 'heavy chain V region' in allrecs[v]['note']][0]
lv=[v for v in allrecs if 'light chain V region' in allrecs[v]['note']][0]
for seq,chain in [(hv,'H'),(lv,'L')]:
 for v,meta in allrecs.items():
  if 'CDR' in meta['note'] and meta['note'].split(' chain')[0].startswith('lanadelumab '+('heavy' if chain=='H' else 'light')):
   i=seq.find(v); print(chain,meta['note'],i+1,i+len(v),v)
# coordinate contacts by antibody chain
from Bio.PDB import NeighborSearch
from Bio.PDB.PDBParser import PDBParser
AA=set('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split())
def coords_contacts(path,ag,fabchains,cut=4.5):
 s=PDBParser(QUIET=True).get_structure('x',path)[0]
 A=[];B=[]
 for r in s[ag]:
  if r.resname in AA:
   for a in r:
    if a.altloc in (' ','A'): A.append((r,a))
 for ch in fabchains:
  for r in s[ch]:
   if r.resname in AA:
    for a in r:
     if a.altloc in (' ','A'): B.append((ch,r,a))
 ns=NeighborSearch([x[2] for x in B]); pairs=set()
 for r,a in A:
  for b in ns.search(a.coord,cut):
   r2=b.get_parent(); c2=r2.get_parent().id
   pairs.add(((ag,r.id[1],r.resname),(c2,r2.id[1],r2.resname)))
 return pairs
for pdb,ag,fab in [('4OGX','A',['H','L']),('4OGY','A',['H','L']),('4OGY','B',['M','N'])]:
 pairs=coords_contacts(f'/app/analysis/raw/pdb/{pdb}.pdb',ag,fab)
 print('\nCONTACTS',pdb,ag,'atomic residue pairs',len(pairs))
 for chain in fab:
  rs=sorted({(x[1][0],x[1][1]) for x in pairs if x[1][0]==chain})
  print(chain,len(rs),rs)
 print('antigen',len({x[0] for x in pairs}),sorted({x[0][1] for x in pairs}))
