import sys,json
from rapidocr_onnxruntime import RapidOCR
img=sys.argv[1];out=sys.argv[2]
engine=RapidOCR();result,elapse=engine(img)
rows=[]
for box,text,score in result or []:
 rows.append({'text':text,'confidence':float(score),'box':box})
json.dump(rows,open(out,'w'),indent=1)
for r in rows: print(f"{r['confidence']:.3f}\t{r['text']}")
