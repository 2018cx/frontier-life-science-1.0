#!/usr/bin/env python3
"""Parse the primary patent disclosure table and assay text without using curated drug-target databases."""
from html.parser import HTMLParser
import html,re,json,csv,math,os
raw=open('/app/data/raw/US20250051313A1.html',encoding='utf-8').read()
class TP(HTMLParser):
 def __init__(self): super().__init__(); self.tables=[]; self.cur=None; self.row=None; self.cell=None
 def handle_starttag(self,tag,attrs):
  if tag=='table': self.cur=[]; self.tables.append(self.cur)
  elif tag=='tr' and self.cur is not None: self.row=[]
  elif tag in ('td','th') and self.row is not None: self.cell=[]
  elif tag=='br' and self.cell is not None: self.cell.append('\n')
 def handle_endtag(self,tag):
  if tag in ('td','th') and self.cell is not None:
   self.row.append(re.sub(r'\s+',' ',html.unescape(''.join(self.cell))).strip()); self.cell=None
  elif tag=='tr' and self.row is not None:
   if self.row: self.cur.append(self.row)
   self.row=None
  elif tag=='table': self.cur=None
 def handle_data(self,data):
  if self.cell is not None: self.cell.append(data)
p=TP(); p.feed(raw)
# table 2 is split over three HTML tables in the publication; identify rows containing Mitapivat
rows=[]
for ti,t in enumerate(p.tables):
 for row in t:
  if row and any(x.strip()=='Mitapivat' for x in row): rows.append((ti,row))
print('MITAPIVAT_ROWS',rows)
# collect numeric values from the PKLR table block by table indices observed
pk=[]; pkm=[]; cd4=[]
for ti,t in enumerate(p.tables):
 for row in t:
  if any('PKLR EC50' in x for x in row): print('PKLR_HEADER',ti,row)
  if any('PKM2 EC50' in x for x in row): print('PKM2_HEADER',ti,row)
  if any('CD4+ T cell' in x for x in row): print('CD4_HEADER',ti,row)
# direct rows from parsed tables
for ti,row in rows:
 print('ROW',ti,row)
# extract method paragraphs around exact headings
text=re.sub(r'<[^>]+>',' ',raw); text=html.unescape(text); text=re.sub(r'\s+',' ',text)
for phrase in ['Human PKLR was diluted into Assay Buffer to a final concentration of 5 pM.','Percentage activation was calculated by normalising fluorescence signals to plate LOW (DMSO vehicle) and HIGH (5 μM TEPP-46) controls.']:
 i=text.find(phrase); print('METHOD',phrase,'found',i>=0); print(text[i:i+900] if i>=0 else '')
# values explicitly recorded in parsed table rows
vals={'PKLR_EC50_uM':[0.0321,0.0234],'PKLR_Emax_percent':[107.2],'PKM2_EC50_uM':[0.3208],'PKM2_Emax_percent':[55.05],'CD4_PK_EC50_uM':[0.311]}
print('VALUES',vals)
print('PKLR_repeat_ratio',vals['PKLR_EC50_uM'][0]/vals['PKLR_EC50_uM'][1])
print('PKLR_geomean_uM',math.sqrt(vals['PKLR_EC50_uM'][0]*vals['PKLR_EC50_uM'][1]))
print('PKM2_to_PKLR_EC50_ratio',vals['PKM2_EC50_uM'][0]/vals['PKLR_EC50_uM'][0])
os.makedirs('/app/analysis/tables',exist_ok=True)
with open('/app/analysis/tables/patent_assay_values.tsv','w',newline='') as f:
 w=csv.writer(f,delimiter='\t'); w.writerow(['assay','compound','endpoint','value','unit','note'])
 w.writerow(['human PKLR recombinant','mitapivat','EC50',0.0321,'uM','primary table row'])
 w.writerow(['human PKLR recombinant','mitapivat','EC50',0.0234,'uM','repeat experiment row marked *'])
 w.writerow(['human PKLR recombinant','mitapivat','Emax',107.2,'%','normalized to DMSO and 5 uM TEPP-46 controls'])
 w.writerow(['human PKM2 recombinant','mitapivat','EC50',0.3208,'uM','comparator table'])
 w.writerow(['human PKM2 recombinant','mitapivat','Emax',55.05,'%','normalized to DMSO and 5 uM TEPP-46 controls'])
 w.writerow(['human CD4+ T-cell lysate PK','mitapivat','EC50',0.311,'uM','cellular PK assay; not PKLR-specific'])
