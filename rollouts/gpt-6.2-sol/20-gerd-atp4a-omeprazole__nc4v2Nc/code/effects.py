"""Independent estimates from plots, assay tables and posted trial results.
Run from /app. Pixel coordinates are in the saved plot crops, origin upper left.
Coordinates are part of the transcription; plotted summary values have no more
precision than their source. No extra biological replicates are inferred.
"""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from PIL import Image
R=Path('analysis/raw'); F=Path('analysis/figures'); T=Path('analysis/tables')
def scale(y,ticks):
 a,b=np.polyfit(*np.array(ticks).T,1);return np.asarray(y)*a+b

def show(title,df):
 print('\n'+title);print(df.to_string(index=False,float_format=lambda x:f'{x:.3f}'));df.to_csv(T/(title+'.tsv'),sep='\t',index=False)

# Blood Fig. 5C: enclosing ranges rather than individual point estimates where
# plotting symbols overlap the horizontally drawn lines; calibrated by 5 ticks.
im=np.asarray(Image.open(R/'blood-f5.jpg').convert('L'))
yaxis=[(y,v) for y,v in zip((560,613,666,719,772),(8,6,4,2,0))]
rows=[]
for group,x0,x1,y0,y1 in [('wild type',123,190,670,716),('Atp4a sublytic',225,285,568,595)]:
 m=im[y0:y1,x0:x1]<155; ry,rx=np.where(m); ylo,yhi=(y0+int(ry.min()),y0+int(ry.max()));lo,hi=sorted(scale([ylo,yhi],yaxis)); rows.append([group,ylo,yhi,lo,hi]);
show('mouse_marker_envelopes',pd.DataFrame(rows,columns=['genotype','min_pixel_y','max_pixel_y','pH_low_envelope','pH_high_envelope']))

# Karasawa Fig. 1a: marker at 2h and raw plot units verified on figure.
# Histamine and 5 umol/kg means sampled from the 2h x-column in the 2x crop.
# Figures 3/4: transcribe absolute means from accompanying text (which has
# OCR/encoding errors in the unit); plot axes confirm uEq/h. Same drug dose.
ys_hist=[127,261]; hist=scale(ys_hist,[(27,400),(116,300),(205,200),(295,100)])
vivo=pd.DataFrame([
 ['histamine',2,5,*hist,'digitized from Fig. 1a'],
 ['carbachol',1,5,163.6,63.4,'Fig. 3 means from result paragraph'],
 ['tetragastrin',1,5,51.4,12.5,'Fig. 4 means from result paragraph']],columns=['agonist','hours_after_challenge','ome_umol_kg','vehicle_ueq_h','ome_ueq_h','input'])
vivo['pct_lower_absolute_output']=100*(1-vivo.ome_ueq_h/vivo.vehicle_ueq_h)
show('guinea_pig_titration',vivo)
print('histamine treated marker ±5px sensitivity range for % lower',np.sort(100*(1-scale([256,266],[(27,400),(116,300),(205,200),(295,100)])/hist[0])))

# Tomoi Fig 5: bar top (bottom for slightly negative datum), not its SE tip.
# Hatched and open positions are read from crop and matched to caption.
tomoi=pd.DataFrame({'dose_uM':[1,10,100],'ome_y':[47,84,150],'famot_y':[None,18,33]})
for w in ['ome','famot']:
 tomoi[w+'_pct_remaining']=scale(tomoi[w+'_y'],[(9,100),(34,80),(59,60),(84,40),(109,20),(133,0),(158,-20)])
show('tomoi_figure5',tomoi)
print('Tomoi interpolated 50% remaining activity, log-dose',10**np.interp(50,tomoi.ome_pct_remaining.iloc[:2][::-1],[1,0]),'uM')
mag=pd.DataFrame({'dose_uM':[0,1,10,100],'ome_activity':[28.3,27.9,26.9,23.4],'famot_activity':[28.3,np.nan,27.0,26.8]})
for w in ['ome','famot']:mag[w+'_pct_remaining']=100*mag[w+'_activity']/mag[w+'_activity'].iloc[0]
show('tomoi_table1_no_potassium',mag)
gland=pd.DataFrame({'dose_uM':[.01,.1,.32,1,10],'O1':[107.6,81.5,40.9,16.9,5.5],'O2':[108.4,96.7,50.8,23.0,6.3],'F1':[88.7,74.3,47.5,22.8,14.1],'F2':[97.2,80.7,49.7,24.7,11.4]})
gland['O_mean']=gland[['O1','O2']].mean(axis=1);gland['F_mean']=gland[['F1','F2']].mean(axis=1)
show('tomoi_table2_histamine_uptake_percent',gland)
print('Karasawa Fig. 9 omeprazole db-cAMP mean residual percent of stimulated control',100*92.3/245)

# Okabe Fig 2: compare the two omeprazole curves at 10^-4 M.
ok=pd.DataFrame({'preincubation_pH':[6.0,7.4],'dose_uM':[100,100],'marker_y':[181,143]})
ok['percent_activity_remaining']=scale(ok.marker_y,[(54,100),(125,50),(196,0)])
show('okabe_figure2_fixed_dose',ok)
# Beil & Sewing Table 3. The last column was transferred 100-fold from
# the 5 uM neutral preincubation, leaving 0.05 uM during measurement.
show('beil_sewing_neutral_dilution', pd.DataFrame({'condition':['continuously at 0.05 uM','continuously at 5 uM','after 5 uM neutral preincubation then dilution'],'percent_remaining':[70.5,28.,87.6],'SEM':[3.4,3.8,5.8]}))
print('Neutral dilution contrast in pp vs continuous 5 uM',87.6-28.)

# Human biopsy Table 1; label densities, NOT occupancy or patient-level replicates.
show('human_biopsy_immunogold_microvilli',pd.DataFrame({'condition':['resting','tetragastrin 15min','omeprazole day 7'],'alpha_per_0p25um2':[8.80,5.91,6.56],'beta_per_0p25um2':[10.03,14.58,15.24]}))

# Registry crossing: paired SE cannot be recovered from marginal SD.
j=json.loads((R/'ct-ph.json').read_bytes());o=j['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'][0];
g={a['id']:a for a in o['groups']};
ms={m['groupId']:dict(m,arm=g[m['groupId']]['title']) for m in o['classes'][0]['categories'][0]['measurements']}
show('human_crossover',pd.DataFrame(ms.values()))
a,b=[float(ms[k]['value']) for k in ('OG001','OG002')];print('crossover design',j['protocolSection']['designModule']['designInfo'],'day','4','analysis n per text',o['populationDescription']);print('pH>4 difference pp',a-b,'equivalent min of four hours',2.4*(a-b));

# Neonatal study Table 2 from publisher's structured measurement table.
from xml.etree import ElementTree as E
x=E.parse(R/'plos-neo.xml');
for t in x.findall('.//table-wrap'):
 for tr in t.findall('.//tr'):
  cells=[' '.join(''.join(v.itertext()).split()) for v in tr]
  if cells and ('reflux index' in cells[0].lower() or cells[0]=='Time with pH <4 (min)'):
   a,b=[float(s.split()[0]) for s in cells[1:3]]; print('neonatal',cells[:3],'contrast',b-a)

# Skov Olsen Table 1 and Fig. 1 (healing bars read from crop).
penta=pd.DataFrame({'arm':['saline','ome145','ome290','ome580','cimetidine'],'basal':[74,43,32,11,35],'stimulated':[279,83,74,29,128]})
penta['stimulated_percent_lower_than_saline']=100*(1-penta.stimulated/penta.stimulated.iloc[0]);show('rat_pentagastrin_titration',penta)
healing=scale([364,317,193],[(420,0),(364,20),(306,40),(249,60),(193,80),(134,100)])
print('Rat mucosal regeneration fig 1 approximate percent, saline/ome145/ome580',healing,'high dose minus saline pp',healing[-1]-healing[0])
