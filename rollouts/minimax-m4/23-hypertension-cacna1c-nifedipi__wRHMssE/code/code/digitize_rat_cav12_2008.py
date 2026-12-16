#!/usr/bin/env python3
"""Digitize WT rat Cav1.2 IC50 bar from Figshare 602216 Figure 4G."""
import numpy as np,json
# Log-axis tick pixels detected from the image and the WT bar top from its filled rectangle.
y=np.array([430,450,493,540],float); logs=np.log10([30,10,1,0.1])
a,b=np.polyfit(y,logs,1); r2=1-((logs-(a*y+b))**2).sum()/((logs-logs.mean())**2).sum()
for top in [530,531,532]: print('bar top y',top,'IC50 uM',10**(a*top+b))
ic=10**(a*531+b); lo=10**(a*532+b); hi=10**(a*530+b)
print('axis R2',r2,'IC50',ic,'pixel range',lo,hi)
json.dump({'WT_rat_Cav1.2_IC50_uM':float(ic),'pixel_range_uM':[float(lo),float(hi)],'axis_r2':float(r2),'protocol_from_figshare_metadata':'80 ms +10 mV pulse from -100 mV holding; Ba2+ current; n=12 shown on figure'},open('/app/analysis/results/rat_cav12_2008_digitized_ic50.json','w'),indent=1)
