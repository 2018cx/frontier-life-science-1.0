from common import *
from itertools import product
from PIL import Image,ImageDraw
from io import BytesIO
def download(url):
 fn=url.split('/')[-1]
 try:
  b=get(url,fn,timeout=20)
  return (fn,len(b),b[:8])
 except requests.HTTPError as e:
  if e.response.status_code !=404:return repr(e)
if __name__=='__main__':
 urls=[f'https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs{s}/MediaObjects/{s.split("-")[0]}_{"20"+s.split("-")[1][1:]}_{int(s.split("-")[2])}_MOESM{i}_ESM.xlsx' for s,i in product(['41467-021-26024-1','41467-022-32793-0','42003-023-05334-8','41586-018-0003-8'],[2,3,4,5,6])]
 urls+= [f'https://cdn.elifesciences.org/articles/47701/elife-47701-fig{i}-v1.jpg' for i in [1,2,3,4,5,6,7,8,'1-figsupp1','2-figsupp1','3-figsupp1','4-figsupp1','5-figsupp1']]
 pool(download,urls,5)
 images=sorted(raw.glob('elife*jpg'));im=Image.new('RGB',(4*320,350*((len(images)+3)//4)),'white');d=ImageDraw.Draw(im)
 for i,f in enumerate(images):
  x=320*(i%4);y=350*(i//4);u=Image.open(f);u.thumbnail((310,315));im.paste(u,(x,y+25));d.text((x,y),f.name,fill='black')
 im.save(base/'figures'/'check.jpg')
