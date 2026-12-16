#!/usr/bin/env python3
"""Measure cell-length and shortening excursions from raw acute mavacamten movies.

SciPy-only, image-level pipeline. Five fluorescence movies are analyzed:
three deposited under mavacamten_0p1uM and two under control. Frame-level
measurements and per-movie summaries are written next to the report.
"""
import json, numpy as np
from PIL import Image
from scipy.ndimage import (gaussian_filter,binary_closing,binary_opening,
                           binary_fill_holes,label)
from scipy.signal import find_peaks,savgol_filter

def otsu(a):
    h,b=np.histogram(a.ravel(),bins=256,range=(0,255))
    p=h.astype(float)/h.sum();c=np.cumsum(p);mu=(p*np.arange(256)).cumsum()
    den=c*(1-c);var=(mu[-1]*c-mu)**2/np.maximum(den,1e-12)
    return b[int(np.argmax(var))]

def seg(a):
    s=gaussian_filter(a.astype(np.float32),2)
    th=otsu(s)
    m=s>th
    m=binary_closing(m,structure=np.ones((9,9)))
    m=binary_opening(m,structure=np.ones((3,3)))
    m=binary_fill_holes(m)
    lab,n=label(m)
    if n==0:return np.zeros_like(m)
    sizes=np.bincount(lab.ravel());sizes[0]=0
    return lab==np.argmax(sizes)

def analyze(movie):
    im=Image.open(f'/app/data/raw/acute_{movie}.tif')
    meta=im.tag_v2.get(270,'').splitlines()
    fi=next(float(x.split('=')[1]) for x in meta if x.startswith('finterval='))
    fs=1/fi
    # Orientation from largest mask component in a representative middle frame.
    im.seek(im.n_frames//2);m=seg(np.asarray(im));ys,xs=np.where(m)
    # Robust angle: iterative covariance on the cell component.
    for _ in range(2):
        cov=np.cov(xs,ys);val,vec=np.linalg.eigh(cov);v=vec[:,np.argmax(val)]
        proj=xs*v[0]+ys*v[1];cross=-xs*v[1]+ys*v[0]
        tp=np.percentile(proj,[1,99]);tc=np.percentile(cross,[2,98])
        keep=(proj>=tp[0])&(proj<=tp[1])&(cross>=tc[0])&(cross<=tc[1])
        xs,ys=xs[keep],ys[keep]
    cov=np.cov(xs,ys);val,vec=np.linalg.eigh(cov);v=vec[:,np.argmax(val)];ang=np.arctan2(v[1],v[0])
    if ang>np.pi/2:ang-=np.pi
    if ang<-np.pi/2:ang+=np.pi
    ca,sa=np.cos(ang),np.sin(ang)
    lens=[];areas=[]
    for i in range(im.n_frames):
        im.seek(i);m=seg(np.asarray(im));ys,xs=np.where(m)
        proj=xs*ca+ys*sa
        p=np.percentile(proj,[0.2,99.8]);lens.append(p[1]-p[0]);areas.append(m.sum())
    lens=np.asarray(lens,float);areas=np.asarray(areas,float)
    # Smooth frame-to-frame noise, then compare each time point to a local
    # 90th-percentile relaxed-length envelope (2 s window).
    sm=savgol_filter(lens,11,2)
    w=max(51,int(fs*2.0)|1);pad=np.pad(sm,(w//2,w//2),mode='edge')
    relax=np.array([np.percentile(pad[i:i+w],90) for i in range(len(sm))])
    short_pct=(relax-sm)/relax*100
    peaks,props=find_peaks(short_pct,prominence=5.0,height=5.0,distance=max(1,int(.35*fs)))
    amps=short_pct[peaks] if len(peaks) else np.array([])
    np.savetxt(f'/app/data/cell_length_{movie}.csv',
               np.c_[np.arange(len(lens))/fs,lens,areas,relax,short_pct],
               delimiter=',',header='seconds,length_px,area_px,rolling_relaxed_px,shortening_pct',comments='')
    return dict(movie=movie,frames=int(im.n_frames),duration_s=float(im.n_frames/fs),fps=fs,
                width=int(im.width),height=int(im.height),cell_angle_deg=float(np.degrees(ang)),
                median_length_px=float(np.median(lens)),p5_length_px=float(np.percentile(lens,5)),
                p95_length_px=float(np.percentile(lens,95)),median_area_px=float(np.median(areas)),
                beats=int(len(peaks)),beat_rate_per_min=float(len(peaks)/(im.n_frames/fs)*60),
                transient_shortening_median_pct=float(np.median(amps)) if len(amps) else None,
                transient_shortening_p95_pct=float(np.percentile(amps,95)) if len(amps) else None,
                full_range_shortening_pct=float((relax.max()-sm.min())/relax.max()*100))

res=[analyze(k) for k in ['mava','mava2','mava3','control','control2']]
for r in res:print(json.dumps(r))
json.dump(res,open('/app/analysis/results_acute_movies.json','w'),indent=2)
