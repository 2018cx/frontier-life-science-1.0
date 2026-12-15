import warnings, json, os, math
warnings.filterwarnings('ignore')
import numpy as np
from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
RES='/app/proof/results'
parser=MMCIFParser(QUIET=True)
def load(p): return parser.get_structure(p,f'/app/data/pdb/{p}.cif')
def heavy(r): return [a for a in r if a.element!='H']
vdw={'C':1.70,'N':1.55,'O':1.52,'S':1.80,'P':1.80,'MG':1.73,'K':2.75,'MN':1.61}
def sasa(points, radii, probe=1.4, n_points=92, cutoff=10.0):
    # Shrake-Ruprecht; points Nx3
    idx=np.arange(n_points)
    z=1-2*idx/(n_points-1); phi=math.pi*(1+5**0.5)*idx
    x=np.sqrt(1-z*z)*np.cos(phi); y=np.sqrt(1-z*z)*np.sin(phi)
    sphere=np.stack([x,y,z],axis=1)
    n=len(points); accessible=np.ones(n,dtype=bool); counts=np.zeros(n)
    for i in range(n):
        d=np.linalg.norm(points-points[i],axis=1)
        neigh=np.where((d<=cutoff)&(np.arange(n)!=i))[0]
        Ri=radii[i]+probe
        buried=0
        for sx,sy,sz in sphere:
            tp=points[i]+Ri*np.array([sx,sy,sz])
            for j in neigh:
                if np.linalg.norm(tp-points[j]) < radii[j]+probe:
                    buried+=1; break
        counts[i]=buried
    area=4*math.pi*np.array([(radii[i]+probe)**2 for i in range(n)])
    return area*(n_points-counts)/n_points
out={}
for pid in ['9WDO','8XFD','14CK']:
    m=next(load(pid).get_models())
    ligs=sorted([r for c in m for r in c if r.get_resname()=='WV2'],key=lambda r:r.parent.id)
    prot=[r for c in m for r in c if r.id[0]==' ']
    copies=[]
    for lig in ligs:
        la=heavy(lig)
        contact_res=set()
        polar=[]; hydrophobic=0; vdw_contacts=0
        for r in prot:
            ds=[]
            for a in la:
                for b in heavy(r):
                    d=np.linalg.norm(a.coord-b.coord); ds.append((d,a,b))
            dmin=min(x[0] for x in ds)
            if dmin<=4.5:
                contact_res.add((r.parent.id,r.id[1],r.get_resname()))
            for d,a,b in ds:
                if 3.0<d<=4.0 and a.element=='C' and b.element=='C': hydrophobic+=1
                if d<=3.5 and a.element in ('N','O') and b.element in ('N','O'):
                    polar.append((round(float(d),2),a.element,a.get_name(),b.element,b.get_name(),
                                  b.get_parent().get_resname(),b.get_parent().id[1],b.get_parent().parent.id))
                if d<=1.2* (vdw.get(a.element,1.7)+vdw.get(b.element,1.7)): vdw_contacts+=1
        # SASA: ligand alone vs ligand + contact residues within 6 A
        nearby_res=[r for r in prot if min(np.linalg.norm(a.coord-b.coord) for a in la for b in heavy(r))<=6.0]
        pts=[a.coord for a in la]; rad=[vdw.get(a.element,1.7) for a in la]
        free=sasa(np.array(pts),np.array(rad)).sum()
        allpts=pts+[b.coord for r in nearby_res for b in heavy(r)]
        allrad=rad+[vdw.get(b.element,1.7) for r in nearby_res for b in heavy(r)]
        bound=sasa(np.array(allpts),np.array(allrad))[:len(la)].sum()
        copies.append({'chain':lig.parent.id,'n_contact_residues':len(contact_res),
                       'contact_residues':sorted(contact_res,key=lambda x:(x[0],x[1])),
                       'polar_contacts_le3.5':polar,'C-C_hydrophobic_pairs_le4.0':hydrophobic,
                       'vdw_contact_pairs':vdw_contacts,
                       'ligand_SASA_free_A2':round(float(free),1),'ligand_SASA_bound_A2':round(float(bound),1),
                       'buried_fraction':round(float(1-bound/free),3)})
    out[pid]=copies
# dimer state occupancy
occ={}
for pid in ['9WDQ','9WDR','9WDT','9WDO']:
    dd=MMCIF2Dict(f'/app/data/pdb/{pid}.cif')
    occ[pid]={'WV2_atom_rows':sum(1 for x in dd['_atom_site.label_comp_id'] if x=='WV2'),
              'chains_with_WV2':sorted({c for c,comp in zip(dd['_atom_site.auth_asym_id'],dd['_atom_site.label_comp_id']) if comp=='WV2'}),
              'all_chains':sorted(set(dd['_atom_site.auth_asym_id']))}
out['occupancy_states']=occ
json.dump(out,open(f'{RES}/pocket_physics.json','w'),indent=1,
          default=lambda o:int(o) if isinstance(o,np.integer) else float(o) if isinstance(o,np.floating) else str(o))
# print compact summary
for pid in ['9WDO','8XFD','14CK']:
    for cp in out[pid]:
        print(pid,'chain',cp['chain'],'contacts',cp['n_contact_residues'],'buried',cp['buried_fraction'],
              'SASA free/bound',cp['ligand_SASA_free_A2'],cp['ligand_SASA_bound_A2'],
              'polar',len(cp['polar_contacts_le3.5']),'hydrophobic',cp['C-C_hydrophobic_pairs_le4.0'])
print('\nPolar contacts in 9WDO:')
for cp in out['9WDO']:
    for x in cp['polar_contacts_le3.5']: print(' ',cp['chain'],x)
print('\noccupancy:', json.dumps(occ,indent=1))
