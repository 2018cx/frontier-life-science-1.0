from pypdf import PdfReader
import re
s=PdfReader('/app/data/raw/msu_table').pages[0].extract_text(extraction_mode='layout')
g={}
for line in s.splitlines():
 m=re.match(r'\s*(MSU|PBS)\s+(.*)',line)
 if m:g[m.group(1)]=[float(v) for v in re.findall(r'\d+(?:\.\d+)?',m.group(2))]
for i,name in enumerate(['cells (million)','MCP-1 (pg)','IL-6 (pg)','IL-1β (pg)']):
 a,sa=g['MSU'][2*i:2*i+2];b,sb=g['PBS'][2*i:2*i+2];print(name,a,sa,b,sb,'difference',round(a-b,3),'fold',round(a/b,2))
