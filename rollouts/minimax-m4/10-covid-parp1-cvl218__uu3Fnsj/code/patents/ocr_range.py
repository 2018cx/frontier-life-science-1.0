#!/usr/bin/env python3
import json, sys
from pathlib import Path
import pymupdf
from rapidocr_onnxruntime import RapidOCR
pdf=Path(sys.argv[1]); out=Path(sys.argv[2]); start=int(sys.argv[3]) if len(sys.argv)>3 else 1; end=int(sys.argv[4]) if len(sys.argv)>4 else 10**9; dpi=float(sys.argv[5]) if len(sys.argv)>5 else 160
engine=RapidOCR(use_cls=False, max_side_len=1400); doc=pymupdf.open(pdf); scale=dpi/72
parts=[]; records=[]
partial=out.with_suffix('.partial.txt')
partial.write_text('')
for idx in range(start-1,min(end,len(doc))):
 page=doc[idx]; pix=page.get_pixmap(matrix=pymupdf.Matrix(scale,scale),alpha=False)
 result,_=engine(pix.tobytes('png'))
 result=[] if not result else sorted(result,key=lambda r:(round(r[0][0][1]/8),r[0][0][0]))
 lines=[r[1] for r in result]
 parts.append(f'\n===== PAGE {idx+1} =====\n'+'\n'.join(lines))
 records.extend({'page':idx+1,'text':r[1],'confidence':float(r[2]),'box':r[0]} for r in result)
 with open(partial,'a') as handle:
  handle.write(parts[-1])
 print(f'page {idx+1}/{len(doc)} lines={len(lines)}',flush=True)
out.with_suffix('.txt').write_text('\n'.join(parts));out.with_suffix('.json').write_text(json.dumps(records,indent=1))
