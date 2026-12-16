import json
from html.parser import HTMLParser
from pathlib import Path
import re

import numpy as np
from PIL import Image

class TableCells(HTMLParser):
    def __init__(self):
        super().__init__()
        self.rows=[];self.in_cell=False
    def handle_starttag(self, tag, attrs):
        if tag=='tr': self.rows.append([])
        if tag in ('td','th'):
            self.in_cell=True;self.rows[-1].append('')
    def handle_endtag(self, tag):
        if tag in ('td','th'):self.in_cell=False
    def handle_data(self, data):
        if self.in_cell: self.rows[-1][-1]+=data

p=TableCells(); text=Path('pk_pmc_table.html').read_text();p.feed(re.search(r'<table.*?</table>',text,re.S)[0]); print(p.rows[0]);print(p.rows[1])
row=next(row for row in p.rows if row[0].strip().startswith('Cmax'))
print('Original plasma measurements',row)
mw=float(json.load(open('chem.json'))['PropertyTable']['Properties'][0]['MolecularWeight'])
for enantiomer,column in [('R',1),('S',5)]:
    total=float(row[column].split('±')[0]); print(enantiomer,'Phase I mean total Cmax nM:',round(total*1000/mw,2))
# Manual image digitization in the original 421 x 303 px image. Y ticks at 0% and 100%.
y0,y100=254.5,10
im=np.asarray(Image.open('pk_fig04.jpg').convert('L'))
for hour,x,y in [(6,92,138),(24,197,143),(36,268,129),(48,338,197),(60,408,187)]:
    assert np.mean(im[y-1:y+2,x-1:x+2])<100
    print(hour,'h no-quinidine mean membrane displacement readout digitized (%)',round((y0-y)*100/(y0-y100)))
