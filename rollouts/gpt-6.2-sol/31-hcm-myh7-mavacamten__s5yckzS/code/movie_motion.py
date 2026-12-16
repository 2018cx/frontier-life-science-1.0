"""Acute drug image series: independent estimate of framewise motion (not force)."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import re,csv,sys
import numpy as np,tifffile,cv2
from scipy.ndimage import gaussian_filter
D=Path('/app/data/raw/movies'); O=Path('/app/analysis/tables'); O.mkdir(exist_ok=True)
cv2.setNumThreads(1)
frames=int(sys.argv[1]) if len(sys.argv)>1 else 80
def analyze(f):
 with tifffile.TiffFile(f) as t:
  p=t.pages[0]; y,x=p.shape; offset=p.dataoffsets[0]; dt=float(t.imagej_metadata['finterval']); px=p.tags['XResolution'].value; um_per_pixel=px[1]/px[0]
  assert p.dtype==np.uint8 and p.databytecounts==(y*x,) and p.compression==1 and offset>=8
  avail=(f.stat().st_size-offset)//(y*x)
  # ImageJ hyperstack is a continuous block before subsequent IFDs; frames after the prefix are absent.
  if avail<frames:
   print('short',f.name,avail,flush=True);return None
  v=np.memmap(f,mode='r',dtype=np.uint8,offset=offset,shape=(frames,y,x))
  # Use the same downsampling and contrast normalization for each series.
  v=np.stack([cv2.resize(a,(x//2,y//2),interpolation=cv2.INTER_AREA) for a in v]); avg=v.mean(axis=0); lo,hi=np.percentile(avg,[35,99]); v=np.clip((v.astype('float32')-lo)*(255/max(hi-lo,1)),0,255).astype('uint8');
  vmean=v.mean(0); mu=gaussian_filter(vmean,2); texture=np.sqrt(np.maximum(gaussian_filter(vmean**2,2)-mu**2,0)); mask=(texture>np.percentile(texture,85));mask[:8,:]=False;mask[-8:,:]=False;mask[:,:8]=False;mask[:,-8:]=False
  traces=[]; divergences=[]; lag=3
  for i in range(0,frames-lag,2):
   flow=cv2.calcOpticalFlowFarneback(v[i],v[i+lag],None,.5,3,19,4,5,1.2,0); inv=np.hypot(flow[:,:,0],flow[:,:,1]);
   traces.append(np.median(inv[mask])*um_per_pixel*2/(dt*lag));
   div=np.gradient(flow[:,:,0],axis=1)+np.gradient(flow[:,:,1],axis=0);divergences.append(-np.quantile(div[mask],.1)/(dt*lag));
  group='mavacamten' if 'Mavacamten' in f.name else 'isoprenaline' if 'Isoprenaline' in f.name else 'control'; date=f.name[:10];well=re.search('Well(.*?)_lif',f.name)[1];
  val=(date,group,well,f.name,y,x,frames,avail,dt,um_per_pixel,*np.quantile(traces,[.5,.9]),np.quantile(divergences,.9));print(*val,flush=True);return val
movies=sorted(D.glob('*.tif'))
with ThreadPoolExecutor(max_workers=8) as e: rows=[r for r in e.map(analyze,movies) if r]
with (O/f'movie_motion_{frames}.tsv').open('w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow('date group well movie height width frames available interval um_per_pixel median_speed_um_s p90_speed_um_s p90_convergence_s'.split());w.writerows(rows)
for date in sorted(set(r[0] for r in rows)):
 for group in ('control','mavacamten','isoprenaline'):
  v=[r for r in rows if r[:2]==(date,group)];print('summary',date,group,'movies',len(v),'wells',sorted({r[2] for r in v}),'median of [median speed, p90 speed, p90 convergence]', np.median([r[-3:] for r in v],axis=0) if v else None)
