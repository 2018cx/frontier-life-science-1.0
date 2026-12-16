import numpy as np
from PIL import Image
from scipy.ndimage import gaussian_filter, uniform_filter1d
from scipy.signal import find_peaks

def analyze(k):
    im=Image.open(f'/app/data/raw/acute_{k}.tif')
    n=im.n_frames; vals=[]; prev=None; correlations=[]
    # central region containing cell; exclude large outer corners
    mask=None; sumsq=None
    for i in range(n):
        im.seek(i); a=np.asarray(im,dtype=np.float32)
        # light denoise; imaging/contraction features are >> pixel noise
        s=gaussian_filter(a,1.0)
        if mask is None:
            # provisional mask; refined on first frame
            bg=np.percentile(s,10)
            mask=(s>bg+8)
            # central bounding box / keep only central 90%
            mask[:16]=False;mask[-16:]=False;mask[:,:32]=False;mask[:,-32:]=False
        x=s[mask]; x=x-x.mean(); sd=x.std()+1e-6; x/=sd
        if prev is not None:
            corr=float(np.mean(x*prev)); correlations.append(corr)
            vals.append(float(np.sqrt(np.mean((x-prev)**2))))
        prev=x
    vals=np.array(vals); corr=np.array(correlations)
    # detrend motion amplitude linearly (photobleaching)
    t=np.arange(len(vals)); coef=np.polyfit(t,vals,1); det=vals-np.polyval(coef,t)
    # FFT dominant frequency 0.2..4 Hz
    fs=1/0.019952; ff=np.fft.rfftfreq(len(vals),1/fs); spec=np.abs(np.fft.rfft(det-det.mean()))
    band=(ff>=0.2)&(ff<=4); fdom=ff[band][np.argmax(spec[band])]
    # contraction cycles: smooth RMS motion, peaks are movement bursts, troughs are between beats
    sm=uniform_filter1d(det,5)
    peaks,_=find_peaks(sm,prominence=max(np.std(sm)*.5,1e-6),distance=int(0.25*fs))
    amp95=np.percentile(det,95)-np.percentile(det,5)
    print(k,'frames',n,'mask_px',mask.sum(),'corr median',np.median(corr),'motion median',np.median(vals),'p95-p5 detrended',amp95,'F dominant',fdom,'motion peaks',len(peaks),'peak rate/min',len(peaks)/(len(vals)/fs)*60)
    # use robust 90% trimmed motion amplitude around beat boundaries
    return det, peaks, fs

for k in ['mava','control']:
    vals,peaks,fs=analyze(k)
    np.savetxt(f'/app/data/processed_acute_motion_{k}.csv',np.c_[np.arange(len(vals))/fs,vals],delimiter=',',header='seconds,detrended_rms_frame_difference',comments='')
