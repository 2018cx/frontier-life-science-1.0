import json,requests
from Bio import Align
from Bio.Data import IUPACData
accs={'KLKB1':'P03952','F11':'P03951','F12':'P00748','PLG':'P00747','KLK1':'P06870','KLK2':'P20151','KLK3':'P07288','PRSS1':'P07477','PRSS2':'P07478','PRSS3':'P35030','F9':'P00740','F10':'P00742','PROC':'P04070'}
# fetch or load; use predicted trypsin protease domains as last stretch from His active site, or UniProt Peptidase S1 annotation
seqs={};domains={}
for gene,acc in accs.items():
 try:d=json.load(open(f'/app/data/raw/uniprot_{acc}.json'))
 except:d=requests.get(f'https://rest.uniprot.org/uniprotkb/{acc}.json',timeout=30).json();json.dump(d,open(f'/app/data/raw/uniprot_{acc}.json','w'))
 seq=d['sequence']['value'];seqs[gene]=seq
 # locate Peptidase S1 domain
 for f in d['features']:
  if f['type']=='Domain' and 'Peptidase S1' in f.get('description',''):
   st=f['location']['start']['value'];en=f['location']['end']['value'];domains[gene]=seq[st-1:en]
# KLKB1 uniprot domain is 391-626, PDB chain starts 391, ends 629
al=Align.PairwiseAligner();al.mode='global';al.match_score=2;al.mismatch_score=-1;al.open_gap_score=-8;al.extend_gap_score=-1
ref=domains['KLKB1']
# Define interface residues from contact analysis and active site positions
# interface list <= 4.5A from structure_metrics (residue numbers in mature numbering same UniProt)
import re
epi=[410,412,414,415,416,418,419,434,435,437,438,439,475,477,478,479,480,483,497,527,528,552,553,554,555,572,573,574,575,578,587,588,597,598,599,600,601,602,603,604,607,608,609,610,611]
print('epitope list',epi)
# select domain residues and compare aligned columns
for g,s in domains.items():
 if g=='KLKB1':continue
 a=al.align(ref,s)[0]
 # map KLKB1 pos -> aligned other residue/-
 mp={};i=j=0
 for x,y in zip(str(a[0]),str(a[1])):
  if x!='-':i+=1
  if y!='-':j+=1
  if x!='-':mp[i]=y
 matches=sum(mp.get(k-390)==ref[k-391] for k in range(391,627))
 # structural align sequence-domain identity
 epi=[k for k in epi if 391<=k<=626]
 epi_ident=sum(mp.get(k-390)==ref[k-391] for k in epi)
 non_epi=[k for k in range(391,627) if k not in set(epi)]
 non_ident=sum(mp.get(k-390)==ref[k-391] for k in non_epi)
 print(g,'domain_len',len(s),'global_id',round(matches/len(ref),3),'epitope_id',epi_ident,'/',len(epi),round(epi_ident/len(epi),3),'non_epi_id',round(non_ident/len(non_epi),3),'gaps',str(a[0]).count('-'),str(a[1]).count('-'))
 # list epitope mismatches
 print('  epitope mismatches',[(k,ref[k-391],mp.get(k-390)) for k in epi if mp.get(k-390)!=ref[k-391]][:20])
