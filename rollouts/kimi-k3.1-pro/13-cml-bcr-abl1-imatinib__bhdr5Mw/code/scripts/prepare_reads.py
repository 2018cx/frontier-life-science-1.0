import gzip,json,sys,os
from Bio.Seq import Seq
# validate suffix explicitly with ambiguous caller breakpoint: choose 22:23288097 based on exact RefSeq exon 14 match.
# That matched exon 2979..3054 begins 23,288,097 and ends 23,288,172.
# The subsequent exon is seen in genomic records and exact chr22 sequence too.
import requests
bcr=Seq.read('analysis/data/NM_004327.4.gb','fasta').seq.upper() if False else None
from Bio import SeqIO
seq=str(SeqIO.read('analysis/data/NM_004327.4.gb','gb').seq).upper()
# Request exact exon sequence from observed coordinates to avoid any implicit off-by-one assumptions.
for start,end,name in [(23288097,23288172,'BCR_exon14'),(23289499,23289576,'BCR_ex15'),(23288000,23289100,'BCR_context'),(130858000,130858200,'ABL1_context')]:
 chrom=22 if name.startswith('BCR') else 9
 r=requests.get(f'https://rest.ensembl.org/sequence/region/human/{chrom}:{start}..{end}:1?content-type=application/json',timeout=45)
 print('ENS_REGION',name,r.status_code)
 if r.ok:
  d=r.json();print('SEQ',name,d['seq']);open(f'analysis/data/{name}.json','w').write(json.dumps(d,indent=2))
# Map each exon explicitly to reference transcript; exact full match defines valid left boundary.
from Bio.Seq import Seq as BioSeq
G=requests.get('https://rest.ensembl.org/sequence/region/human/22:23285000..23292000:1?content-type=application/json',timeout=45).json()['seq'].upper()
for ft in SeqIO.read('analysis/data/NM_004327.4.gb','gb').features:
 if ft.type!='exon':continue
 start=int(ft.location.start)+1;end=int(ft.location.end);exon=str(SeqIO.read('analysis/data/NM_004327.4.gb','gb').seq)[start-1:end].upper()
 if 2205<=start<=3160:
  hits=[i+23285000 for i in range(len(G)-len(exon)+1) if G[i:i+len(exon)]==exon]
  print('EXON',start,end,'MATCH_START',hits,'IF_END', [x+len(exon)-1 for x in hits])
# BCR donor coordinate reported by Star-Fusion is 23290413; use its suffix e14 only if indexed.
# Match transcript e13/e14 suffixes independently then maximize exact suffix.
suffix=str(SeqIO.read('analysis/data/NM_004327.4.gb','gb').seq)[2858:3054].upper()
local_g=requests.get('https://rest.ensembl.org/sequence/region/human/22:23287800..23291000:1?content-type=application/json',timeout=45).json()['seq'].upper()
print('MAX_BCR_SUFFIX_BY_DONOR_POS')
for pos in [23288172,23288297,23288298,23288195,23288197,23290413,23288097]:
 best=0;best_state=''
 for cut in range(1,len(suffix)+1):
  i=pos-23287800
  if local_g[i-cut:i]==suffix[-cut:]:best=cut
 print(pos,'exact_suffix',best,local_g[pos-23287800-best:pos-23287800], 'DEFAULT_CHECK', best>10)
# Precise RefSeq exon 14 ends at 3054; use its exact genomic full match to get its true last base.
exon14=str(SeqIO.read('analysis/data/NM_004327.4.gb','gb').seq)[2978:3054].upper()
hs=[i for i in range(len(G)-len(exon14)+1) if G[i:i+len(exon14)]==exon14]
print('BCR_EXON14',hs)
start=23285000+hs[0]-1;end=start+len(exon14)-1
print('BOUNDARIES',start,end,'EXON_MATCH',G[hs[0]:hs[0]+len(exon14)]==exon14)
# Last 76 nt of exon and beginning of ABL exon at 130854065 (1-based).
left=exon14[-76:]
right=requests.get('https://rest.ensembl.org/sequence/region/human/9:130854065..130854140:1?content-type=application/json',timeout=45).json()['seq'].upper()
ablref=str(SeqIO.read('analysis/data/NM_005157.6.gb','gb').seq).upper()[273:]
print('RIGHT_IS_ABL_EXON2',right[:50],ablref[:50],right==ablref[:76])
junct=left+right
open('analysis/data/raw_fusion_target.fa','w').write('>BCR_ABL1_exact_exon14_exon2\n'+junct+'\n')
json.dump({'BCR_exon14_chr38_start':start,'BCR_exon14_chr38_end':end,'ABL_exon2_chr38_start':130854065,'BCR_e14_end_RefSeq':3054,'ABL_e2_start_RefSeq':274,'junction':junct,'BCR_match':str(SeqIO.read('analysis/data/NM_004327.4.gb','gb').seq).upper()[2978:3054]==exon14,'ABL_match':right==ablref[:76]},open('analysis/data/fusion_reference_metadata.json','w'),indent=2)
print('JUNCTION',junct,'BCR_LEFT',left,'ABL_RIGHT',right)
