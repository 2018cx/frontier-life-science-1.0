from pathlib import Path
from html.parser import HTMLParser
from html import unescape
import re
D=Path('/app/data'); h=(D/'patent_primary.html').read_text()
def text(s):return re.sub(r'\s+',' ',unescape(re.sub(r'<[^>]*>',' ',s))).strip()
for line in h.splitlines():
 if 'carboxamide (compound 112)' in line and 'Example 13' in line:print('Chemical identity in patent:',text(line))
mark=h.index('>TABLE 1<'); pos=h.index('>112</td>',mark); start=h.rfind('<tr ',mark,pos); stop=h.index('</tr>',pos)+5; table=h[start:stop];
for row in re.findall(r'<tr\b.*?</tr>',table,flags=re.S):
 v=[text(c) for c in re.findall(r'<td\b.*?</td>',row,flags=re.S)]
 if v and (v[0]=='112' or 'TNIK' in v or 'Compound #' in v):print('Primary Table 1 cells:',v)
for ex,begin,end in [(65,'>Example 65:', '>Example 66:'),(66,'>Example 66:', '>Example 67:')]:
 block=h.split(begin)[-1].split(end)[0];
 for line in block.splitlines():
  if any(key in line for key in ['ATP CONCENTRATION','CONTROL INHIBITOR','COMPOUND CONCENTRATION','INCUBATION:','compounds having an IC50','percentage of the DMSO control']): print(ex,text(line)[:330])
