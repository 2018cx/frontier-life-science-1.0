from rapidocr import RapidOCR
from pathlib import Path
r=RapidOCR(params={'EngineConfig.onnxruntime.intra_op_num_threads':2,'EngineConfig.onnxruntime.inter_op_num_threads':2})
for key in ['sulfox-391','sulfox-392','sulfox-393','gpase-653','gpase-654','gpase-655','sew-558','sew-559']:
 print(key,flush=True);o=r('analysis/raw/'+key+'.png');Path('analysis/logs/'+key+'.txt').write_text('\n'.join(f'{tuple(int(v) for v in b.mean(axis=0))}\t{t}' for b,t in zip(o.boxes,o.txts)))
 for t in o.txts:
  if any(s in t.lower() for s in ['figure','table','omepra','sulphid','omepra','pka','sulphon']): print(t,flush=True)
