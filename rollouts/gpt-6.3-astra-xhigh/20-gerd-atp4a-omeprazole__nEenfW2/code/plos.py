from common import *
from PIL import Image,ImageDraw
from io import BytesIO
def fig(args):
 id,n=args;fn=f'{id}_{n}.png';url=f'https://journals.plos.org/plosone/article/figure/image?size=large&id=10.1371/journal.pone.{id}.g{n:03d}';b=get(url,fn);im=Image.open(BytesIO(b));return fn,im.size
if __name__=='__main__':
 jobs=[(r[0],int(i))for a in sys.argv[1:] for r in [a.split('_')] for i in r[1]];pool(fig,jobs,5)
 out=Image.new('RGB',(1200,300*((len(jobs)+3)//4)),'white');d=ImageDraw.Draw(out)
 for j,(id,n) in enumerate(jobs):
  f=raw/f'{id}_{n}.png'; x=j%4*300;y=j//4*300
  if f.exists():
   u=Image.open(f);u.thumbnail((290,265));out.paste(u,(x,y+24));d.text((x+5,y+2),f.stem,fill='black')
 out.save(base/'figures'/('screen'+jobs[0][0]+'.png'))
