"""(a) polar contacts between deucravacitinib (LB7) and TYK2 JH2 in PDB 6NZP;
(b) 2Fo-Fc electron density (PDBe map r6nzp) at the ligand atoms vs. solvent and protein."""
import gemmi, numpy as np, json
R='/app/data/raw/pdb'
st=gemmi.read_structure(R+'/6NZP.cif.gz'); model=st[0]
doc=gemmi.cif.read(R+'/6NZP.cif.gz').sole_block()
print('2Fo-Fc map:',list(doc.find_values('_pdbx_database_related'))[:0])
m=gemmi.read_ccp4_map(R+'/6nzp.ccp4'); m.setup(0.0, gemmi.MapSetup.Full); m.grid.normalize()
print('map grid',m.grid.nu,m.grid.nv,m.grid.nw,'spacing',m.grid.spacing[0])
prot=[]
for ch in model:
    for r in ch:
        info=gemmi.find_tabulated_residue(r.name)
        if info is not None and info.is_amino_acid():
            for a in r:
                if a.element.name!='H': prot.append((ch.name,r.name,r.seqid.num,a.name,np.array([a.pos.x,a.pos.y,a.pos.z])))
P=np.array([p[4] for p in prot])
res={}
for ch in model:
    for r in ch:
        if r.name!='LB7': continue
        L=[(a.name,np.array([a.pos.x,a.pos.y,a.pos.z]),a.element.name) for a in r if a.element.name!='H']
        LA=np.array([l[1] for l in L])
        print('\nChain',ch.name)
        hb=[]
        D=np.sqrt(((LA[:,None,:]-P[None,:,:])**2).sum(-1))
        for i,(ln,lp,le) in enumerate(L):
            for j in np.where(D[i]<3.6)[0]:
                p=prot[j]
                if le in('N','O') and p[3][0] in('N','O'):
                    hb.append((ln,p[1],p[2],p[3],round(float(D[i,j]),2),'backbone' if p[3] in('N','O','C') else 'sidechain'))
                    print('  H-bond candidate: ligand %s -- %s%d %s  %.2f A (%s)'%(ln,p[1],p[2],p[3],D[i,j],'backbone' if p[3] in('N','O','C') else 'sidechain'))
        dens=[m.grid.interpolate_value(gemmi.Position(*lp)) for _,lp,_ in L]
        print('  2Fo-Fc density at %d ligand heavy atoms: mean %.2f sigma, min %.2f, frac>1sigma %.2f'%(len(dens),np.mean(dens),np.min(dens),np.mean(np.array(dens)>1)))
        near=np.where(D.min(0)<4.2)[0]
        pdens=[m.grid.interpolate_value(gemmi.Position(*prot[j][4])) for j in near]
        print('  density at pocket protein atoms (<4.2 A): mean %.2f sigma'%np.mean(pdens))
        # solvent reference: random points within 8 A of ligand centroid, >3.5 A from every model atom (incl. waters, ligand)
        allA=np.array([[a.pos.x,a.pos.y,a.pos.z] for c in model for r in c for a in r if a.element.name!='H'])
        c=LA.mean(0); rng=np.random.default_rng(0); vals=[]
        while len(vals)<300:
            q=c+rng.uniform(-8,8,3)
            if np.linalg.norm(q-c)>8 or np.sqrt(((allA-q)**2).sum(1)).min()<3.5: continue
            vals.append(m.grid.interpolate_value(gemmi.Position(*q)))
        vals=np.array(vals)
        print('  density at %d solvent points within 8 A: mean %.2f sigma, frac>1sigma %.3f'%(len(vals),vals.mean(),(vals>1).mean()))
        # shifted-ligand control: ligand translated 4 A along x/y/z diagonal, points must stay >3.3 A from atoms
        sh=[]; 
        for d in [(4,0,0),(-4,0,0),(0,4,0),(0,-4,0),(0,0,4),(0,0,-4),(3,3,3),(-3,-3,-3)]:
            q=LA+np.array(d)
            ok=np.all(np.sqrt(((allA[None,:,:]-q[:,None,:])**2).sum(-1)).min(1)>3.0)
            if ok: sh+= [m.grid.interpolate_value(gemmi.Position(*x)) for x in q]
        sh=np.array(sh)
        if len(sh): print('  density at ligand atoms translated by 3-4 A (%d positions, unoccupied): mean %.2f sigma, frac>1sigma %.3f'%(len(sh),sh.mean(),(sh>1).mean()))
        res[ch.name]=dict(hbonds=hb,lig_density_mean=float(np.mean(dens)),lig_density_min=float(np.min(dens)),solvent_mean=float(vals.mean()),shift_mean=float(sh.mean()) if len(sh) else None)
json.dump(res,open('/app/analysis/tables/6nzp_ligand_density.json','w'),indent=1,default=str)
