#!/usr/bin/env python3
import gemmi, numpy as np, json, math
SF='/app/analysis/data/6NZP-sf.cif'; PDB='/app/analysis/data/6NZP.pdb'
r=gemmi.as_refln_blocks(gemmi.cif.read(SF))[0]
mtz=gemmi.CifToMtz().convert_block_to_mtz(r)
arr=mtz.array; lab=mtz.column_labels()
hkl=arr[:,[lab.index('H'),lab.index('K'),lab.index('L')]].astype(np.int32)
fp=arr[:,lab.index('FP')].astype(float); depfc=arr[:,lab.index('FC')].astype(float)
work=arr[:,lab.index('FreeR_flag')]==0

def calc_grid(st):
 dc=gemmi.DensityCalculatorX(); dc.d_min=2.35; dc.rate=1.5; dc.blur=0
 dc.set_grid_cell_and_spacegroup(st); dc.initialize_grid(); dc.put_model_density_on_grid(st[0])
 return gemmi.transform_map_to_f_phi(dc.grid,half_l=False,use_scale=True)

def calc_fc(st):
 g=calc_grid(st); v=g.get_value_by_hkl(hkl); return np.asarray(v)

full=gemmi.read_structure(PDB)
fc_full=calc_fc(full)
print('full model vs deposited FC amplitude correlation',np.corrcoef(np.abs(fc_full),depfc)[0,1])
print('full model vs FP amplitude correlation',np.corrcoef(np.abs(fc_full),fp)[0,1])
# omit both LB7 copies
omit=gemmi.read_structure(PDB)
removed=0
for ch in omit[0]:
 for i in range(len(ch)-1,-1,-1):
  if ch[i].name=='LB7': del ch[i]; removed+=1
print('ligands removed',removed)
fc_omit=calc_fc(omit)
# scale Fc to work-set FP; allow resolution-dependent B by bin-specific scaling
def scale_fc(fc):
 amp=np.abs(fc); k=np.zeros_like(amp); b=np.zeros_like(amp)
 d=1/np.sqrt(np.array([mtz.cell.calculate_1_d2(tuple(int(x) for x in h)) for h in hkl]))
 # use 20 reciprocal-resolution bins, work reflections only
 edges=np.quantile(d[work],np.linspace(0,1,21)); edges[0]-=1e-9;edges[-1]+=1e-9
 for lo,hi in zip(edges[:-1],edges[1:]):
  m=work&(d>=lo)&(d<hi)
  kk=(fp[m]*amp[m]).sum()/(amp[m]**2).sum(); k[m]=kk
  b[~work&(d>=lo)&(d<hi)]=kk
 return amp*k, d
fo_fc,d=scale_fc(fc_omit)
# Add omit difference map coefficients and model-omit phases
mtz.add_column('FOFC_OMIT','F'); mtz.add_column('PHIC_OMIT','P')
arr=mtz.array; lab=mtz.column_labels()
arr[:,lab.index('FOFC_OMIT')]=fp-fo_fc
arr[:,lab.index('PHIC_OMIT')]=np.degrees(np.angle(fc_omit))%360
mapgrid=mtz.transform_f_phi_to_map('FOFC_OMIT','PHIC_OMIT',sample_rate=3.0)
# robust sigma over physically finite map points
a=np.asarray(mapgrid.array,dtype=float).ravel(); a=a[np.isfinite(a)&(np.abs(a)<1e6)]
med=np.median(a); mad=np.median(np.abs(a-med))*1.4826
# Ligand atom sampling in original model
ligvals={}; peaks={}
for ch in full[0]:
 for res in ch:
  if res.name!='LB7': continue
  vals=[]; local=[]
  for at in res:
   if at.element.name=='H': continue
   vals.append(mapgrid.interpolate_value(at.pos))
   # local maximum within 0.8 A grid shell
   p=at.pos; best=-1e99
   for dx in np.arange(-0.8,0.81,0.2):
    for dy in np.arange(-0.8,0.81,0.2):
     for dz in np.arange(-0.8,0.81,0.2):
      if dx*dx+dy*dy+dz*dz<=0.64:
       best=max(best,mapgrid.interpolate_value(gemmi.Position(p.x+dx,p.y+dy,p.z+dz)))
   local.append(best)
  ligvals[ch.name]={'atom_values':vals,'local_max_0p8A':local,'mean_sigma':float((np.mean(vals)-med)/mad),
                   'median_sigma':float((np.median(vals)-med)/mad),'min_sigma':float((np.min(vals)-med)/mad),
                   'max_sigma':float((np.max(vals)-med)/mad),'mean_local_peak_sigma':float((np.mean(local)-med)/mad),
                   'n_atoms_positive':int(np.sum(np.array(vals)>med)),'n_atoms':len(vals)}
# protein atom control
prot=[]
for ch in full[0]:
 for res in ch:
  if res.entity_type==gemmi.EntityType.Polymer:
   for at in res:
    if at.element.name!='H': prot.append(mapgrid.interpolate_value(at.pos))
prot=np.array(prot)
out={'method':'mFo-DFc map after deleting both LB7 ligands from the coordinate model; Fc recalculated with gemmi DensityCalculatorX; Fc scaled to FP in 20 resolution bins using work reflections',
     'full_model_Fc_vs_deposited_Fc_amplitude_r':float(np.corrcoef(np.abs(fc_full),depfc)[0,1]),
     'full_model_Fc_vs_FP_amplitude_r':float(np.corrcoef(np.abs(fc_full),fp)[0,1]),
     'omit_Fc_vs_FP_amplitude_r':float(np.corrcoef(np.abs(fc_omit),fp)[0,1]),
     'map_median':float(med),'map_robust_sigma':float(mad),'ligands_removed':removed,
     'ligand':ligvals,
     'protein_atom_control':{'n':len(prot),'mean_sigma':float((prot.mean()-med)/mad),'median_sigma':float((np.median(prot)-med)/mad),
       'fraction_above_map_median':float(np.mean(prot>med))}}
json.dump(out,open('/app/analysis/results/6NZP_omit_map.json','w'),indent=1)
print(json.dumps(out,indent=1))
