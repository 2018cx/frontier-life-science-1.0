from Bio import SeqIO,Align,Seq
import requests,pandas as pd,json,re
# RefSeq exon coordinates, exact splice-joint validation against GRCh38 genomic sequence.
bcr=SeqIO.read('analysis/data/NM_004327.4.gb','gb');abl=SeqIO.read('analysis/data/NM_005157.6.gb','gb')
g=requests.get('https://rest.ensembl.org/sequence/region/human/22:23288000..23293000:1?content-type=application/json',timeout=45).json()['seq'].upper()
pos=23290413
spliced_exons=[]
for ft in bcr.features:
 if ft.type=='exon':
  start=int(ft.location.start)+1;end=int(ft.location.end);exon=str(bcr.seq[ft.location.start:ft.location.end]).upper()
  if end>2000 and start<4200:
   hits=[]
   for i in range(len(g)-len(exon)+1):
    if g[i:i+len(exon)]==exon:hits.append(i)
   hits_rc=[]
   for i in range(len(g)-len(exon)+1):
    if g[i:i+len(exon)]==str(Seq.Seq(exon).reverse_complement()):hits_rc.append(i)
   print('BCR_EXON',start,end,'FORWARD_MATCH_COORDS',hits,'RC',hits_rc)
   if hits or hits_rc:spliced_exons.append((start,end,exon,hits,hits_rc))
print('BCR_AROUND_END',bcr.seq[2960:3070])
print('GENOME_AROUND_BREAK',g[pos-23288000-80:pos-23288000+80])
# Select immediately preceding exon whose suffix exactly matches reference suffix, with one exact boundary.
suffix=str(bcr.seq[2790:3054]).upper()
for cut in range(20,len(suffix)-20):
 if g[pos-23288000-cut:pos-23288000]==suffix[-cut:]:best=cut
print('EXACT_BCR_SUFFIX_MATCH_LENGTH',best,'SUFFIX',suffix[-best:])
a=str(abl.seq).upper();
# common ABL1 exon 2 begins at 274 (1-based) in this accession.
ref_abl=a[273:]
print('ABL1_EXON_2',ref_abl[:100])
ablgen=requests.get('https://rest.ensembl.org/sequence/region/human/9:130854064..130854200:1?content-type=application/json',timeout=45).json()['seq'].upper()
print('ABL_GENOMIC_FIRST',ablgen[:100])
for offset in [-2,-1,0,1,2]:
 first=ref_abl[:60]
 print('ABL_EXACT_START_OFFSET',offset,ablgen[offset:offset+60]==first)
# prefix start from 1 should include AG, splice junction donor at previous base.
junc=suffix[-best:]+ablgen[0:]
print('JUNCTION',junc,'BCR_bp',pos,'ABL_CODING_pos',130854065)
print('BCR_MATCH',junc[:best]==str(bcr.seq[3054-best:3054]))
print('ABL_MATCH',junc[best:best+100]==ablgen[:100])
open('analysis/data/raw_fusion_target.fa','w').write('>BCR_ABL1_candidate_p210_e13_a2\n'+junc+'\n')
json.dump({'BCR_suffix_length':best,'BCR_accession':'NM_004327.4','ABL_accession':'NM_005157.6','GRCh38_BCR_donor':23290413,'GRCh38_ABL_exon_start':130854065,'junction':junc},open('analysis/data/fusion_reference_metadata.json','w'),indent=2)
