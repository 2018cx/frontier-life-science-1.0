import json, pickle
from Bio import Align
accs={'TYK2':'P29597','JAK1':'P23458','JAK2':'O60674','JAK3':'P52333'}
ranges={'TYK2':(589,875),'JAK1':(583,855),'JAK2':(545,809),'JAK3':(521,781)}
seqs={}
for g,acc in accs.items():
    d=json.load(open('work/tyk2_uniprot.json' if g=='TYK2' else f'work/{acc}.json'))
    a,b=ranges[g]; seqs[g]=d['sequence']['value'][a-1:b]
al=Align.PairwiseAligner(); al.mode='global'; al.match_score=2; al.mismatch_score=-1; al.open_gap_score=-4; al.extend_gap_score=-1
pocket=[595,597,598,603,640,642,671,687,688,689,690,691,692,693,694,738,739,741,758]
def map_residues(tg):
    a=al.align(seqs['TYK2'],seqs[tg])[0]
    ystart,tstart=ranges['TYK2'][0],ranges[tg][0]
    yb,tb=a.aligned
    mapping={}
    for (ys,ye),(ts,te) in zip(yb,tb):
        for k in range(ye-ys):
            mapping[ystart+ys+k]=tstart+ts+k
    return [(p,seqs['TYK2'][p-ystart],mapping.get(p),seqs[tg][mapping[p]-tstart] if mapping.get(p) else '-') for p in pocket], a
allrows={}
for g in ('JAK1','JAK2','JAK3'):
    rows,a=map_residues(g); allrows[g]=rows
    same=sum(1 for _,ya,_,ta in rows if ya==ta)
    print(f'\nTYK2 JH2 pocket -> {g} (identical {same}/{len(rows)}):')
    for p,ya,tp,ta in rows:
        print(f'  TYK2 {ya}{p:4d} {"==" if ya==ta else "!="} {g} {ta}{str(tp):>5}')
for g in ('JAK1','JAK2','JAK3'):
    a=al.align(seqs['TYK2'],seqs[g])[0]; yb,tb=a.aligned; ident=tot=0
    for (ys,ye),(ts,te) in zip(yb,tb):
        for k in range(ye-ys):
            tot+=1; ident+= seqs['TYK2'][ys+k]==seqs[g][ts+k]
    print(f'JH2 identity TYK2 vs {g}: {ident}/{tot} = {ident/tot:.3f}')
pickle.dump(allrows,open('work/pocket_map.pkl','wb'))
