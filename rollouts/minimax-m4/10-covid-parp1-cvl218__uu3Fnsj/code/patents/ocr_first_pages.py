#!/usr/bin/env python3
import json, pathlib, sys
import pymupdf
from rapidocr_onnxruntime import RapidOCR
root=pathlib.Path('/app/analysis/patents/us')
engine=RapidOCR()
records=[]
for i,p in enumerate(sorted(root.glob('*.pdf'))):
    try:
        doc=pymupdf.open(p)
        pages=[]
        for page in doc[:2]:
            pix=page.get_pixmap(matrix=pymupdf.Matrix(2.2,2.2),alpha=False)
            result,_=engine(pix.tobytes('png'))
            lines=[] if not result else [r[1] for r in sorted(result,key=lambda r:(round(r[0][0][1]/8),r[0][0][0]))]
            pages.append('\n'.join(lines))
        rec={'id':p.stem,'pages':len(doc),'text':'\n===== PAGE 2 =====\n'.join(pages)}
        records.append(rec)
        print(i+1,p.stem,len(doc),len(rec['text']),flush=True)
    except Exception as e:
        records.append({'id':p.stem,'error':repr(e)})
        print('ERROR',p,e,flush=True)
(root/'first_pages_ocr.json').write_text(json.dumps(records,indent=1))
