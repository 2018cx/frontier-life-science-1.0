from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=Path('/app/analysis');
with (p/'tables/raster_exchange.tsv').open() as f: a=list(csv.DictReader(f,delimiter='\t'))
with (p/'tables/recombinant_exchange.tsv').open() as f: b=list(csv.DictReader(f,delimiter='\t'))
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none'});
fig,ax=plt.subplots(1,2,figsize=(9,3.9),layout='constrained'); colors=['#256184','#b55129','#276956'];
for i,(k,l) in enumerate([('S1d_WT','Wild type'),('S1d_V122I','V122I')]):
 z=[r for r in a if r['series']==k];t=[float(r['time_h']) for r in z];y=[float(r['mixed_band_percent']) for r in z];ax[0].plot(t,y,'o-',label=l,color=colors[i]);
ax[0].set(title='A. V122I changes exchange in buffer',ylabel='Mixed tetramer band (%)',xlabel='Time (h)',ylim=(0,59));ax[0].legend(frameon=False,loc='lower right');
for i,c in enumerate([0,5,10]):
 z=[r for r in b if int(r['tafamidis_uM'])==c];t=[float(r['time_h']) for r in z];lo=np.array([float(r['lowest_marker']) for r in z]);hi=np.array([float(r['highest_marker']) for r in z]);ax[1].plot(t,(lo+hi)/2,'o-',label=f'{c} µM',color=colors[i],lw=1.4);ax[1].fill_between(t,lo,hi,alpha=.15,color=colors[i]);
ax[1].set(title='B. Tafamidis suppresses WT exchange',ylabel='Normalized exchange (assay scale)',xlabel='Time (h)',ylim=(-.04,1.33));ax[1].legend(title='Tafamidis',frameon=False,loc='upper left');
for a in ax:a.set_xticks([0,12,24,36,48]);a.grid(axis='y',alpha=.18);a.set_axisbelow(True)
for ext in ['svg','png']:fig.savefig(p/'figures'/f'exchange_reanalysis.{ext}',dpi=210)
print('Saved SVG and PNG. Right panel shaded range spans the two displayed mixing conditions, no confidence interval.')
