import numpy as np
from scipy.optimize import curve_fit
s=open('wang.jnb','rb').read()
def col(p,n=7):
 print(s[p:p+10]);return np.pad(np.ndarray((n,),dtype='<f8',buffer=s,offset=p+16,strides=(16,)),(0,7-n),constant_values=np.nan)
x=col(4912892);a=np.array([col(i,n) for i,n in zip([4913100,4913292,4913468,4913628,4913820,4914012],[7,6,5,7,7,7])]);print(x,a);print('worksheet mean',col(4914204));print('10 to 50 change',a[:,3]-a[:,2]);
for y in [np.nanmean(a[:5],0),np.nanmean(a,0),col(4914204)]:
 mask=np.isfinite(y);print(y,curve_fit(lambda x,k,h,m:m/(1+(k/x)**h),x[mask],y[mask],p0=[30,1,.9],bounds=([.001,.1,0],[1e5,5,1]))[0])
