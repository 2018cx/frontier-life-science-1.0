from rapidocr_onnxruntime import RapidOCR
from PIL import Image
r=RapidOCR(intra_op_num_threads=2,inter_op_num_threads=2)
for k in ['2042454_p2_crop','2042454_p3_crop','2432788_p3_crop','12849842_image9','12849842_image10']:
 p='/app/analysis/figures/'+k+'.png'; a,_=r(p,text_score=.42); print(k,Image.open(p).size); print([(tuple(round(sum(x[i] for x in q)/4) for i in [0,1]),t) for q,t,c in a] if a else None,flush=True)
