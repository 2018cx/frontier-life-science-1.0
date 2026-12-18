from Bio import SeqIO,Align
import json
seq={a:str(next(SeqIO.parse(f'/app/analysis/data/{a}.fasta','fasta')).seq) for a in ['P31639','P13866']}
al=Align.PairwiseAligner();al.mode='global';al.match_score=2;al.mismatch_score=-1;al.open_gap_score=-10;al.extend_gap_score=-0.5
a=al.align(seq['P31639'],seq['P13866'])[0]
# construct mapping through aligned coordinates
m2={};m1={}
for (as_,ae),(bs,be) in zip(a.aligned[0],a.aligned[1]):
 for x,y in zip(range(as_,ae),range(bs,be)):
  m2[x+1]=y+1;m1[y+1]=x+1
print('lengths',len(seq['P31639']),len(seq['P13866']),'aligned pairs',len(m2),'identity',sum(seq['P31639'][x-1]==seq['P13866'][m2[x]-1] for x in m2)/len(m2),'score',a.score)
contacts=json.load(open('/app/analysis/out/8HEZ_dapagliflozin_contacts_4p5A.json'))
rows=[];same=0
for c in contacts:
 p=c['seqid'];q=m2.get(p);aa=seq['P31639'][p-1];bb=seq['P13866'][q-1] if q else 'GAP';same+=aa==bb
 rows.append({'sglt2_pos':p,'sglt2_aa':aa,'sglt1_pos':q,'sglt1_aa':bb,'conserved':aa==bb,'min_distance_A':c['min_dist']})
print('contacts mapped',sum(x['sglt1_aa']!='GAP' for x in rows),'conserved',same)
for x in rows: print(x)
# 10A pocket context maybe residues within 6A and conservation
