import gemmi,numpy as np
b=gemmi.cif.read('analysis/data/pdb/r8zmlsf.ent.gz')[0]
t=b.find(['_refln.index_h','_refln.index_k','_refln.index_l','_refln.pdbx_r_free_flag','_refln.F_meas_au','_refln.F_calc_au'])
F=np.array([float(v) if v not in ['?','.'] else np.nan for v in t.column(4)])
C=np.array([float(v) if v not in ['?','.'] else np.nan for v in t.column(5)])
free=np.array([int(v) for v in t.column(3)])
print('TABLE',len(F),'R_free_count_no29null',sum(free==0),'R_work_count',sum(free!=0),'measured_nonnull',sum(np.isfinite(F)))
for is_free in [True,False]:
 mask=np.isfinite(F)&np.isfinite(C)&((free==0) if is_free else (free!=0));f=F[mask];c=C[mask];sc=f@c/(c@c)
 print('GROUP',{'free':is_free,'n':len(f),'scale':float(sc),'R':float(np.abs(f-sc*c).sum()/f.sum()),'correlation':float(np.corrcoef(f,c)[0,1])})
mask=np.isfinite(F)&np.isfinite(C);f=F[mask];c=C[mask];sc=f@c/(c@c)
print('ALL',{'n':len(f),'scale':float(sc),'R':float(np.abs(f-sc*c).sum()/f.sum()),'correlation':float(np.corrcoef(f,c)[0,1])})
