from pathlib import Path
import numpy as np,gemmi
A=Path(__file__).parent
cr=gemmi.read_ccp4_map(str(A/'emd_18188.map.gz'),setup=True); grid=cr.grid
print('grid',grid.shape,grid.unit_cell, [cr.header_i32(i) for i in (5,6,7)], [cr.header_float(i) for i in (50,51,52)])
s=gemmi.read_structure(str(A/'8Q6J.cif')); print('model chains',[(c.name,len(c)) for c in s[0]])
atoms=lambda c:[a for r in c if r.entity_type==gemmi.EntityType.Polymer for a in r if a.name=='CA']; ca={c.name:atoms(c) for c in s[0]};rng=np.random.default_rng(18188)
# Compare density at model C-alpha sites to the density after rigid translation
# of an entire chain. Localized alternative sites use matched shifts, not independent atoms.
shift=rng.normal(size=(999,3)); shift/=np.linalg.norm(shift,axis=1)[:,None]; shift*=rng.uniform(8,15,size=(999,1));
for ch,aa in ca.items():
 if not aa:continue
 p=np.array([[a.pos.x,a.pos.y,a.pos.z] for a in aa]); obs=np.median([grid.interpolate_value(gemmi.Position(*v)) for v in p]); bg=np.array([np.median([grid.interpolate_value(gemmi.Position(*v)) for v in p+sh]) for sh in shift]); print(ch,len(p),'C-alpha map median',obs,'translated medians',np.quantile(bg,[.025,.5,.975]),'number >= observed',sum(bg>=obs))
