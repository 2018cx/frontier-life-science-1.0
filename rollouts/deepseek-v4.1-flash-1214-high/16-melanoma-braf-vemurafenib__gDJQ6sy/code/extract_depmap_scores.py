import csv
common=set(open('/app/analysis/AchillesCommonEssentialControls.csv').read().splitlines()[1:])
noness=set(open('/app/analysis/AchillesNonessentialControls.csv').read().splitlines()[1:])
highvar=set(open('/app/analysis/AchillesHighVarianceGeneControls.csv').read().splitlines()[1:])
path='BRAF MAP2K1 MAP2K2 RAF1 ARAF KRAS NRAS HRAS NF1 PTEN RAC1 DUSP4 DUSP6 SPRY2 SPRY4 ETV4 ETV5 FOSL1 CCND1 MYC PHLDA1 MAPK1 MAPK3 SOS1 GRB2 PTPN11 TP53 RB1'.split()
wanted=common|noness|highvar
with open('/app/analysis/CRISPRGeneEffect.csv',newline='') as f, open('/app/analysis/depmap_selected_scores.csv','w',newline='') as o:
 r=csv.reader(f); h=next(r); keep=[0]
 cats={}
 for i,name in enumerate(h[1:],1):
  sym=name.split(' (')[0]
  if name in wanted or name in common or name in noness or name in highvar or sym in path:
   keep.append(i); cats[i]=('path' if sym in path else 'common' if name in common else 'nonessential' if name in noness else 'highvar')
 w=csv.writer(o); w.writerow([h[i] for i in keep])
 for row in r:
  if row: w.writerow([row[i] for i in keep])
import json
json.dump({'columns':{h[i]:cats[i] for i in keep[1:]}},open('/app/analysis/depmap_selected_metadata.json','w'),indent=2)
print('columns kept',len(keep)-1,'rows',sum(1 for _ in open('/app/analysis/depmap_selected_scores.csv'))-1)
