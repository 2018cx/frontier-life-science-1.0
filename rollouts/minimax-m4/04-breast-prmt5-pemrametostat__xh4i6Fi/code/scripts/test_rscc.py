import gemmi, numpy as np
st=gemmi.read_structure('/app/data/structure/9MGL.cif')
doc=gemmi.cif.read('/app/data/structure/9MGL-sf.cif'); rb=gemmi.as_refln_blocks(doc)[0]
mtz=gemmi.CifToMtz().convert_block_to_mtz(rb)
obs=mtz.transform_f_phi_to_map('FWT','PHWT',sample_rate=3.0)
dc=gemmi.DensityCalculatorX(); dc.d_min=2.25; dc.rate=1.5
dc.set_grid_cell_and_spacegroup(st); dc.initialize_grid(); dc.add_model_density_to_grid(st[0]); calc=dc.grid
lig=st[0]['A']['701'][0]
uc=obs.unit_cell
atoms=[]
for a in lig:
    if a.element.name=='H': continue
    f=uc.fractionalize(a.pos)
    atoms.append([f.x%1, f.y%1, f.z%1])
atoms=np.array(atoms)
nu,nv,nw=obs.nu,obs.nv,obs.nw
for radius in [1.0,1.5,2.0,2.5,3.0]:
    idx=set()
    for f in atoms:
        for iu in range(int(np.floor((f[0]-radius/uc.a)*nu)), int(np.ceil((f[0]+radius/uc.a)*nu))+1):
            for iv in range(int(np.floor((f[1]-radius/uc.b)*nv)), int(np.ceil((f[1]+radius/uc.b)*nv))+1):
                for iw in range(int(np.floor((f[2]-radius/uc.c)*nw)), int(np.ceil((f[2]+radius/uc.c)*nw))+1):
                    idx.add((iu%nu,iv%nv,iw%nw))
    idx=np.array(sorted(idx))
    # grid Cartesian coordinates
    xyz=np.column_stack([idx[:,0]/nu*uc.a,idx[:,1]/nv*uc.b,idx[:,2]/nw*uc.c])
    # periodic minimum distances
    dmin=np.full(len(idx),np.inf)
    for f in atoms:
        d=xyz-np.array([f[0]*uc.a,f[1]*uc.b,f[2]*uc.c])
        d-=np.round(d/np.array([uc.a,uc.b,uc.c]))*np.array([uc.a,uc.b,uc.c])
        dmin=np.minimum(dmin,np.sqrt((d**2).sum(1)))
    sel=dmin<=radius
    ii=idx[sel]
    o=obs.array[ii[:,0],ii[:,1],ii[:,2]]; c=calc.array[ii[:,0],ii[:,1],ii[:,2]]
    print(radius,len(ii),np.corrcoef(o,c)[0,1],o.mean(),c.mean(),o.min(),o.max())
