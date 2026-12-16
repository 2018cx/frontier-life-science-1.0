import re,fitz
from pathlib import Path
pdf=fitz.open('data/fda_integrated')
for i,p in enumerate(pdf,1):
 text=p.get_text(sort=True)
 Path(f'data/fda_page_{i}.txt').write_text(text)
 for l in text.splitlines():
  if re.search(r'(EC50|recombinant|Km for PEP|Table \d+.{0,25}(PK[- R]|activity)|Figure \d+.{0,25}(PK[- R]|activity)|baseline PK activity|catalytic efficien)',l,re.I):print(i,l.strip()[:170])
