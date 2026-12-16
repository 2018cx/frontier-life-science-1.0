from pathlib import Path
from collections import Counter
import pymupdf
P=Path('/app/data/raw');F=Path('/app/analysis/figures');
seq={'2030802':[12,14],'2042454':[0,1,2],'2432788':[2],'2931244':[2],'14135090':[7]}
for k,pages in seq.items():
 q=next(iter((P/f'dep_{k}_4_files').glob('*.pdf')),None)
 if not q:continue
 d=pymupdf.open(q)
 for i in pages:
  page=d[i];print(k,i+1,page.rect,len(page.get_drawings()),len(page.get_images()),' '.join(page.get_text().split())[:1500]); page.get_pixmap(matrix=pymupdf.Matrix(1.45,1.45)).save(F/f'{k}_p{i+1}.png')
  print(Counter((v['type'],v['color'],v['fill'],len(v['items'])) for v in page.get_drawings()).most_common(18))
