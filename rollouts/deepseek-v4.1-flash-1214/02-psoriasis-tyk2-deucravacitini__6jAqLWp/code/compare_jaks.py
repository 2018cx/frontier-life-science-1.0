import json
from Bio import Align
seqs={}
for name,acc in [('TYK2','P29597'),('JAK1','P23458'),('JAK2','O60674'),('JAK3','P52333')]:
 path='data/TYK2_P29597.json' if acc=='P29597' else f'data/{acc}.json'
 j=json.load(open(path));seq=j['sequence']['value']; domains=[]
 for f in j['features']:
  if f['type']=='Domain' and 'kinase' in f.get('description','').lower():domains.append((f['location']['start']['value'],f['location']['end']['value'],f['description']))
 seqs[name]=(seq,domains)
print({k:v[1] for k,v in seqs.items()})
contacts=[595,596,597,598,603,640,642,671,687,688,689,690,691,692,693,694,738,739,741,758,759]
tyk,td=seqs['TYK2']; start,end=589,875
# Domain identifiers derived from UniProt's kinase domain annotations; JH2 is first protein-kinase-like domain in each family.
aligner=Align.PairwiseAligner();aligner.mode='global';aligner.match_score=2;aligner.mismatch_score=-1;aligner.open_gap_score=-10;aligner.extend_gap_score=-0.5
out={}
for name in ['JAK1','JAK2','JAK3']:
 seq,doms=seqs[name]; ds,de,desc=doms[0]; a=aligner.align(tyk[start-1:end],seq[ds-1:de])[0]
 pairs={}
 for (ti,tj),(si,sj) in zip(a.aligned[0],a.aligned[1]):
  for x,y in zip(range(ti,tj),range(si,sj)): pairs[start+x]=(ds+y,seq[ds+y-1])
 vals=[pairs.get(p) for p in contacts]; matches=sum(1 for p,v in zip(contacts,vals) if v and v[1]==tyk[p-1])
 # global domain identity
 al=sum(1 for (ti,tj),(si,sj) in zip(a.aligned[0],a.aligned[1]) for x,y in zip(range(ti,tj),range(si,sj)) if tyk[start+x-1]==seq[ds+y-1]); pair=sum(tj-ti for ti,tj in a.aligned[0])
 out[name]={'domain': [ds,de], 'global_pair_identity':al/pair,'contact_identity':matches/len(contacts),'contact_map':{str(p):{'tyk2':tyk[p-1],'mapped_pos':v[0] if v else None,'homolog':v[1] if v else None} for p,v in zip(contacts,vals)}}
print(json.dumps(out,indent=2));json.dump(out,open('results/jak_pocket_sequence.json','w'),indent=2)
