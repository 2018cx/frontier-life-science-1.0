import gemmi,numpy as np,pandas as pd,gzip,xml.etree.ElementTree as ET
m=gemmi.read_mtz_file('analysis/data/pdb/8ZML_structure_factors.mtz')
print('labels',m.column_labels())
a=m.array;h=m.make_miller_array();print('miller',h.shape,h.max(0),'matrix',a.shape)
d=m.cell.calculate_d_array(h)
for name,mask in [('all',np.ones(len(d),bool)),('reported',(d>=2.489)&(d<=65.995))]:
 F=a[mask,4];C=a[mask,6];good=np.isfinite(F)&np.isfinite(C);F=F[good];C=C[good]
 scale=(F@C)/(C@C)
 corr=np.corrcoef(F,C)[0,1];r=np.nansum(abs(F-scale*C))/np.nansum(F)
 print('modeled reflection_QL',name,len(F),np.sum(mask),'scale',scale,'correlation',corr,'scaleR',r)
# R free/work specifically as reflection consistency to precomputed R (without sigma weights deals unknown ML exact).
free=m.rfree_column();print('FREE labels',free,free.column_id if hasattr(free,'column_id') else '')
print('FREE labels types',[(c.label,c.type,c.dataset_id) for c in m.columns])
print('free vals',m.array[:,3].min(),m.array[:,3].max(),"Rfree count metadata")
