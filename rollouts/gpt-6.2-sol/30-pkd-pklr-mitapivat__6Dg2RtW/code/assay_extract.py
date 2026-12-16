import pymupdf as fitz
from rapidocr_onnxruntime import RapidOCR
from pathlib import Path
p=fitz.open('data/fda_integrated')
ocr=RapidOCR(intra_op_num_threads=2,inter_op_num_threads=2)
for n in (132,133,226):
 for j,i in enumerate(p[n-1].get_images(full=True)):
  x=p.extract_image(i[0]);name=Path('data',f'fda-{n}-{j}.'+x['ext']);name.write_bytes(x['image']);print(name,flush=True)
  boxes,_=ocr(str(name))
  if boxes:
   for coords,text,c in boxes:
    print(int(coords[0][0]),int(coords[0][1]),text,round(c,2))
