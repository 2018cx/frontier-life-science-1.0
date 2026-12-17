"""Local deletion sensitivity analysis. A geometry stress test, never an affinity calculation.
Start with all three equivalent alignments and an intact process control, with/without a steric envelope for VX7.
"""
import os
os.environ['OPENMM_CPU_THREADS']='1'
from pathlib import Path
import numpy as np,pandas as pd,random
import openmm as mm
from openmm import app,unit as u
from scipy.spatial.distance import cdist
from structures import read,coords,protein,xyz,drug,out,reference,mutant
from Bio.SeqUtils import seq1

modeldir=out/'local_models'
modeldir.mkdir(exist_ok=True)
ff=app.ForceField('amber14/protein.ff14SB.xml')
platform=mm.Platform.getPlatformByName('CPU')

def unitvec(x):return x/np.linalg.norm(x)

def dihedral(a,b,c,d):
    z=unitvec(c-b);x=a-b;x=x-z*(x@z);y=np.cross(z,x)
    return np.degrees(np.arctan2((d-c)@y,(d-c)@x))

def segment(pr,gap):
    # Fixed 299-323 boundaries. Renumber only the in-memory segment after the deleted position.
    sel=pr[pr.resid.between(299,323)&(pr.resid!=gap)]
    top=app.Topology();chain=top.addChain('A');xx=[]
    for n,group in sel.groupby('resid'):
        newnum=n-int(gap>0 and n>gap)
        r=top.addResidue(group.label_comp_id.iloc[0],chain,id=str(newnum))
        for a,pos in zip(group.itertuples(),xyz(group)):
            top.addAtom(a.label_atom_id,app.Element.getBySymbol(a.type_symbol),r)
            xx.append(pos)
    # Terminal oxygen for ff14SB terminal template. Both ends far from the deletion are held tight.
    g=sel[sel.resid==323]; C,CA,O=[xyz(g[g.label_atom_id==k])[0] for k in ['C','CA','O']]
    xx.append(C+1.25*unitvec(unitvec(C-O)+unitvec(C-CA)))
    top.addAtom('OXT',app.element.oxygen,r);top.createStandardBonds()
    assert ''.join(seq1(r.name) for r in top.residues())==(mutant[298:322] if gap else reference[298:323])
    random.seed(4821)
    model=app.Modeller(top,u.Quantity(np.array(xx)/10,u.nanometers))
    model.addHydrogens(ff,platform=platform)
    return model

radii={'C':1.70,'N':1.55,'O':1.52,'S':1.80}
def build(model,pr,q):
    top=model.topology
    x0=model.positions.value_in_unit(u.nanometer)
    x0=np.array(x0)
    syst=ff.createSystem(top,nonbondedMethod=app.NoCutoff,constraints=None,removeCMMotion=False)
    nb=[f for f in syst.getForces() if isinstance(f,mm.NonbondedForce)][0]
    # Uniform dielectric 4 in the fragment to damp unscreened dipoles / terminal charges.
    for i in range(nb.getNumParticles()):
        charge,sigma,eps=nb.getParticleParameters(i);nb.setParticleParameters(i,charge/2,sigma,eps)
    for e in range(nb.getNumExceptions()):
        a,b,prod,sigma,eps=nb.getExceptionParameters(e);nb.setExceptionParameters(e,a,b,prod/4,sigma,eps)
    atoms=list(top.atoms());idx=[a.index for a in atoms if a.element.symbol!='H']
    restraint=mm.CustomExternalForce('0.5*(anchor+weak*level)*((x-x0)^2+(y-y0)^2+(z-z0)^2)')
    for p in ['anchor','weak','x0','y0','z0']:restraint.addPerParticleParameter(p)
    restraint.addGlobalParameter('level',100.)
    for i in idx:
        a=atoms[i];r=a.residue.index;end=min(r,top.getNumResidues()-1-r)
        strong=20000 if end<=3 else (2000 if end<=5 else 0)
        weak=1 if a.name in ['N','CA','C','O'] else 0.1
        restraint.addParticle(i,[strong,weak,*x0[i]])
    syst.addForce(restraint)
    # Soft excluded volume to fixed scaffold heavy atoms and optional co-ligand pose, no attractive terms.
    # Nearest 8 A at start includes a buffer for displaced atoms. No external repulsion at the capped ends.
    outside=pr[~pr.resid.between(299,323)]
    env=np.vstack([xyz(outside),xyz(q)])
    elements=list(outside.type_symbol)+list(q.type_symbol)
    local=[i for i in idx if 2<=atoms[i].residue.index<top.getNumResidues()-2]
    near=cdist(10*x0[local],env)<8
    wall=mm.CustomExternalForce('0.5*wallK*((1-lig)+lig*envelope)*max(0,rad-sqrt((x-xx)^2+(y-yy)^2+(z-zz)^2))^2')
    wall.addGlobalParameter('envelope',0.)
    wall.addGlobalParameter('wallK',50000.)
    for p in ['lig','rad','xx','yy','zz']:wall.addPerParticleParameter(p)
    for a,j in zip(*np.where(near)):
        i=local[a];rad=.095*(radii[atoms[i].element.symbol]+radii[elements[j]])
        wall.addParticle(i,[float(j>=len(outside)),rad,*(env[j]*.1)])
    syst.addForce(wall)
    ctx=mm.Context(syst,mm.VerletIntegrator(.001),platform,{'Threads':'1','DeterministicForces':'true'})
    return ctx,x0

def assess(model,x,pr,q,pdb,gap,mode):
    atoms=list(model.topology.atoms());ids=np.array([int(a.residue.id) for a in atoms]);names=np.array([a.name for a in atoms]);heavy=np.array([a.element.symbol!='H' for a in atoms]);
    tag=f'{pdb}_gap{gap}_{mode}'
    with (modeldir/(tag+'.pdb')).open('w') as f:app.PDBFile.writeFile(model.topology,x*u.angstrom,f,keepIds=True)
    def point(i,name):return x[(ids==i)&(names==name)][0]
    rows=[]
    for j in range(304,317):
        pn,pa,pc,nn,na,nc=[point(i,k) for i in [j,j+1] for k in ('N','CA','C')]
        omega=dihedral(pa,pc,nn,na)
        phi=dihedral(point(j-1,'C'),pn,pa,pc);psi=dihedral(pn,pa,pc,nn)
        chi=np.nan if 'CB' not in names[ids==j] else np.linalg.det([pn-pa,pc-pa,point(j,'CB')-pa])
        rows.append(dict(model=tag,n=j,omega=omega,phi=phi,psi=psi,C_N=np.linalg.norm(pc-nn),chirality=chi))
    geom=pd.DataFrame(rows)
    dlig=cdist(x,xyz(q));local=heavy&(ids>=305)&(ids<=(315 if gap else 316))
    run=heavy&(ids>=310)&(ids<=(311 if gap else 312))
    ring=run&np.isin(names,['CG','CD1','CD2','CE1','CE2','CZ'])
    ring0=xyz(pr[(pr.resid==312)&pr.label_atom_id.isin(['CG','CD1','CD2','CE1','CE2','CZ'])]).mean(0)
    centroids=[x[ring&(ids==j)].mean(0) for j in np.unique(ids[ring])]
    distcenter=min(np.linalg.norm(ctr-ring0) for ctr in centroids)
    other=xyz(pr[~pr.resid.between(299,323)])
    vs_rest=cdist(x[local],other)
    oldca=xyz(pr[(pr.label_atom_id=='CA')&(pr.resid!=gap)&pr.resid.between(299,323)])
    ca_shift=np.linalg.norm(x[names=='CA']-oldca,axis=1)
    return dict(pdb=pdb,skip=gap,mode=mode,cn_min=geom.C_N.min(),cn_max=geom.C_N.max(),max_trans_deviation=180-abs(geom.omega).min(),min_chirality=geom.chirality.min(),
                pos_phi=' '.join(str(i) for i in geom.loc[geom.phi>0,'n']),max_CA_move=max(ca_shift),min_other=vs_rest.min(),
                ring_offset=distcenter,min_ring_VX=dlig[ring].min(),pairs_ring_45=(dlig[ring]<=4.5).sum(),min_seg_VX=dlig[local].min(),pairs_seg_45=(dlig[local]<=4.5).sum()),geom

def run():
    results=[];allgeom=[]
    for pdb in ['6O2P','8EIQ']:
        d=coords(read(pdb));pr=protein(d);q=drug(d)
        for gap in [0,310,311,312]:
            m=segment(pr,gap);ctx,x0=build(m,pr,q)
            for mode in ['absent','steric']:
                ctx.setPositions(x0)
                ctx.setParameter('envelope',float(mode=='steric'))
                for restr,tol in [(1500,5.),(100,1.)]:
                    ctx.setParameter('level',restr)
                    mm.LocalEnergyMinimizer.minimize(ctx,tol,2000)
                st=ctx.getState(getPositions=True,getForces=True)
                x=st.getPositions(asNumpy=True).value_in_unit(u.angstrom)
                result,geom=assess(m,x,pr,q,pdb,gap,mode)
                result['force_RMS']=np.sqrt(np.mean(st.getForces(asNumpy=True).value_in_unit(u.kilojoule_per_mole/u.nanometer)**2))
                results.append(result);allgeom.append(geom)
            del ctx
    df=pd.DataFrame(results);print(df.to_string(index=False))
    df.to_csv(out/'local.csv',index=False);pd.concat(allgeom).to_csv(out/'local_geometry.csv',index=False)
if __name__=='__main__':run()
