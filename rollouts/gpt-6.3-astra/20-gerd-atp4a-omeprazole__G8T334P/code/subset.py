import tarfile,os,json,numpy as np
os.chdir(os.path.dirname(os.path.abspath(__file__)))
if os.path.isfile('geo.tar'):
 with tarfile.open('geo.tar') as src,tarfile.open('nag.tar','w') as dst:
  for i in range(3):
   r=src.next();print(r.name);dst.addfile(r,src.extractfile(r))
x=next(x for x in json.load(open('trials'))['studies'] if 'NCT02037477' in str(x));a=x['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'][0];print(a['groups'],a['populationDescription']);v=np.array([[float(m['value']) for m in c['categories'][0]['measurements']] for c in a['classes'][:3]]);print([i['title'] for i in a['classes'][:3]],v,v[2]-v[0]);
