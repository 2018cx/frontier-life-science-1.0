from rapidocr import RapidOCR
from pathlib import Path
r=RapidOCR()
for f in sorted(Path('analysis/figures').glob('*-ocr.png')):
 print(f.name,flush=True)
 o=r(str(f))
 if o.boxes is not None:
  for b,t,s in zip(o.boxes,o.txts,o.scores):
   print(tuple(int(v) for v in b.mean(axis=0)),t,round(s,2),flush=True)
