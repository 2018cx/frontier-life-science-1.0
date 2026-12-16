import numpy as np
from PIL import Image
from scipy.ndimage import gaussian_filter,binary_closing,binary_opening,binary_fill_holes,label
from scipy.signal import find_peaks,savgol_filter
import json,collections

def seg(a):
    s=gaussian_filter(a.astype(np.float32),2)
    bg=np.percentile(s,10); hi=np.percentile(s,99.5); th=bg+.20*(hi-bg)
    m=s>th
    m=binary_closing(m,structure=np.ones((9,9)))
    m=binary_opening(m,structure=np.ones((3,3)))
    m=binary_fill_holes(m)
    lab,n=label(m)
    if n==0:return np.zeros_like(m)
    sizes=np.bincount(lab.ravel());sizes[0]=0
    return lab==np.argmax(sizes)

def analyze(k):
    im=Image.open(f'/app/data/raw/acute_{k}.tif')
    fs=1000/float(im.tag_v2.get(49777) or 0) if False else None
    desc=im.tag_v2.get(270,'').splitlines()
    finterval=next((float(x.split('=')[1]) for x in desc if x.startswith('finterval=')),None)
    fs=1/finterval
    # Determine orientation once from average mask over 41 evenly spaced frames.
    idxs=np.linspace(0,im.n_frames-1,41).astype(int)
    axis=[]
    for i in idxs:
        im.seek(int(i));m=seg(np.asarray(im))
        ys,xs=np.where(m)
        if len(xs):axis.append([xs.mean(),ys.mean(),m.sum()])
    arr=np.array(axis)
    # direction of cell axis as x/y covariance between first and last interior frames
    im.seek(idxs[15]);m=seg(np.asarray(im));ys,xs=np.where(m);cov=np.cov(xs,ys)
    val,vec=np.linalg.eigh(cov);v=vec[:,np.argmax(val)];ang=np.arctan2(v[1],v[0])
    if ang>np.pi/2:ang-=np.pi
    if ang<-np.pi/2:ang+=np.pi
    lens=[];areas=[]
    for i in range(im.n_frames):
        im.seek(i);m=seg(np.asarray(im));ys,xs=np.where(m)
        proj=xs*np.cos(ang)+ys*np.sin(ang)
        p=np.percentile(proj,[0.2,99.8]);lens.append(p[1]-p[0]);areas.append(m.sum())
    lens=np.array(lens);areas=np.array(areas)
    # baseline is relaxed/long state; shortening excursions are local minima relative to rolling high envelope.
    sm=savgol_filter(lens,11,2)
    # rolling 95th percentile is an approximate relaxed length
    w=max(51,int(fs*2.0)|1)
    pad=np.pad(sm,(w//2,w//2),mode='edge');relax=np.array([np.percentile(pad[i:i+w],90) for i in range(len(sm))])
    short=(relax-sm)/relax*100
    # Count transient shortening excursions >8% with prominence >5%
    pk,props=find_peaks(short,prominence=5,distance=int(.35*fs),height=5)
    frac=short[pk] if len(pk) else np.array([])
    # robust summary of non-excursion baseline and peak transient
    result=dict(movie=k,frames=int(im.n_frames),duration_s=float(im.n_frames/fs),fps=fs,
                width=im.width,height=im.height,angle_deg=float(np.degrees(ang)),
                median_length_px=float(np.median(lens)),p5_length=float(np.percentile(lens,5)),p95_length=float(np.percentile(lens,95)),
                median_area_px=float(np.median(areas)),beats=int(len(pk)),
                beat_rate_per_min=float(len(pk)/(im.n_frames/fs)*60),
                transient_shortening_median_pct=float(np.median(frac)) if len(frac) else None,
                transient_shortening_p95_pct=float(np.percentile(frac,95)) if len(frac) else None,
                full_range_shortening_pct=float((relax.max()-sm.min())/relax.max()*100),
                segmentation_mask_median_px=float(np.median(areas)))
    np.savetxt(f'/app/data/cell_length_{k}.csv',np.c_[np.arange(len(lens))/fs,lens,areas,relax,short],delimiter=',',header='seconds,length_px,area_px,rolling_relaxed_px,shortening_pct',comments='')
    return result

res=[analyze(k) for k in ['mava','mava2','mava3','control','control2']]
for r in res:print(json.dumps(r))
json.dump(res,open('/app/analysis/results_cell_length.json','w'),indent=2)
for grp in ['mava','control']:
    rr=[x for x in res if x['movie'].startswith(grp)]
    print('\nGROUP',grp,len(rr),'median_length',np.median([x['median_length_px'] for x in rr]))
