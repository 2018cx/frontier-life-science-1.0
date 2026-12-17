# Simplified unweighted Fobs-Fcalc omit check, using the original deposited coordinates; no refinement.
import gemmi as g,numpy as np,os
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
s=g.read_structure('cifs/1udt.cif.gz');b=g.cif.read('1udt-sf.cif.gz').sole_block();r=b.find_mmcif_category('_refln.');print('reflections',len(r));print('status',np.unique(list(b.find_values('_refln.status')),return_counts=True));print('space group',s.spacegroup_hm)
arr=[(int(t[3]),int(t[4]),int(t[5]),float(t[7]),t[6]=='f') for t in r if t[6] in ['o','f'] and t[7] not in ['?','.']];hkl=np.array([x[:3] for x in arr],dtype=np.int32);fo=np.array([x[3] for x in arr]);free=np.array([x[4] for x in arr]);d=s.cell.calculate_d_array(hkl);print('usable, free, resolution',len(d),sum(free),d.min(),d.max());models=[s[0].clone(),s[0].clone()];loc=[]
for c in models[0]:
 for i in range(len(c)-1,-1,-1):
  if c[i].name=='VIA':loc.extend([(a.name,g.Position(*a.pos.tolist())) for a in c[i] if not a.is_hydrogen()]);del c[i]
# scale amplitudes by resolution (20 shells); never fit on holdout reflections
bins=np.digitize(1/d**2,np.quantile((1/d**2)[~free],np.arange(1,20)/20));atomdens={};print('atoms',len(loc));assert len({tuple(p.tolist()) for n,p in loc})==33;assert np.allclose([p.tolist() for n,p in loc],[a.pos.tolist() for c in s[0] for r in c if r.name=='VIA' for a in r])
for state,model in zip(['omit','full'],models):
 calc=g.DensityCalculatorX();calc.d_min=d.min();calc.rate=2.;calc.set_grid_cell_and_spacegroup(s);calc.put_model_density_on_grid(model);fc=g.transform_map_to_f_phi(calc.grid).get_value_by_hkl(hkl)
 for i in range(20):
  t=(bins==i)&(~free);a=abs(fc[t]);fc[bins==i]*=np.sum(a*fo[t])/np.sum(a**2)
 for use in [~free,free]: print(state,len(fo[use]),'simple R',abs(fo[use]-abs(fc[use])).sum()/fo[use].sum())
 coeff=(fo-abs(fc))*np.exp(1j*np.angle(fc));mp=g.ComplexAsuData(s.cell,s.find_spacegroup(),hkl[~free],np.ascontiguousarray(coeff[~free],dtype=np.complex64)).transform_f_phi_to_map(sample_rate=4);mp.normalize();v=np.array([mp.interpolate_value(a) for _,a in loc]);atomdens[state]=v;print(state,'working-set difference sigma at VIA atoms, median mean min max n>3',np.median(v),v.mean(),v.min(),v.max(),sum(v>3));
 if state=='omit':
  rng=np.random.default_rng(777);null=[]
  for x,y,z in rng.uniform(0,1,(1000,3)):
   delta=s.cell.orthogonalize(g.Fractional(x,y,z));null.append(np.median([mp.interpolate_value(a+delta) for _,a in loc]))
  print('translated sites, n, 95%, max, >=observed',len(null),np.quantile(null,.95),max(null),sum(null>=np.median(v)))
with open('tables/omit.tsv','w') as f:
 print('atom','omit','full',sep='\t',file=f)
 for (nm,pos),v,w in zip(loc,atomdens['omit'],atomdens['full']):print(nm,v,w,sep='\t',file=f)
