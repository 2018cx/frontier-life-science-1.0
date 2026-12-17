from pathlib import Path
import json,sys
from pprint import pprint
raw=Path(__file__).resolve().parent/'raw'
def outcomes(n):return json.load(open(raw/(n+'.json')))['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']
if __name__=='__main__':
 for n in sys.argv[1:]:
  if ':' in n:
   name,no=n.split(':'); pprint({k:v for k,v in outcomes(name)[int(no)].items() if k!='analyses'},width=160); continue
  for i,o in enumerate(outcomes(n)): print(n,i,o['title'][:145],o.get('timeFrame','')[:65])
