from bs4 import BeautifulSoup as B
from pathlib import Path
import json
for path in sorted(Path('analysis/raw').glob('*primary.html')):
 s=B(path.read_bytes(),'html.parser'); print('\n',path,s.title.get_text(strip=True)); print('TABLES');
 for e in s.select('table'):
  print(' | '.join(' '.join(x.stripped_strings) for x in e.select('tr'))[:2200]);
 print('FIGURES')
 for e in s.select('figure'):
  print(e.get('id'),[(a.get('src'),a.get('alt')) for a in e.select('img')], ' '.join(e.stripped_strings)[:550]);
 print('SUPPLEMENT',[(a.get_text(' ',strip=True),a.get('href')) for a in s.select('a') if ('supp' in str(a.get('href','')).lower() or '/bin/' in str(a.get('href','')))][:30]);
j=json.load(open('analysis/raw/ct-ph.json'));print(j['protocolSection']['designModule']);print(json.dumps(j['resultsSection']['outcomeMeasuresModule'],indent=1));
