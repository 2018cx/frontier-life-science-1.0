from Bio.PDB import PDBParser
import numpy as np, json, math, itertools, os
P='/app/analysis/pdb/'
parser=PDBParser(QUIET=True)
std=set('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split())

def load(pid):
    s=parser.get_structure(pid,P+pid+'.pdb')
    chains={c.id:{r.id[1]:r for r in c if (r.id[0]==' ' and r.resname in std) or r.resname=='DGJ'} for c in s[0] if c.id[0] in 'ABCD'}
    return s,chains

def coords(res,names):
    return np.array([res[a].coord for a in names if a in res],float)

def fit(mobile,target):
    m=np.array(mobile); t=np.array(target); mc=m.mean(0); tc=t.mean(0)
    u,sv,vt=np.linalg.svd((m-mc).T@(t-tc)); R=svt=None
    # paired covariance above gives R such that (m-mc) @ R
    R=u@vt
    if np.linalg.det(R)<0: u[:,-1]*=-1; R=u@vt
    trans=tc-mc@R
    return lambda x:np.asarray(x)@R+trans

def ca_rmsd(c1,c2,nums):
    a=np.array([c1[n]['CA'].coord for n in nums]); b=np.array([c2[n]['CA'].coord for n in nums]); return float(np.sqrt(((a-b)**2).sum(axis=1).mean()))

def best_map(c1,c2):
    ans=[]
    for n1,r1 in zip(c1.keys(),none): pass

def analyze_pair(apo, bnd):
    _,ca=load(apo); _,cb=load(bnd); results=[]
    for aid in ca:
      for bid in cb:
        nums=sorted(set(ca[aid])&set(cb[bid]))
        nums=[n for n in nums if 'CA' in ca[aid][n] and 'CA' in cb[bid][n]]
        if len(nums)<20: continue
        ff=fit([cb[bid][n]['CA'].coord for n in nums],[ca[aid][n]['CA'].coord for n in nums])
        pred=ff(np.array([cb[bid][n]['CA'].coord for n in nums])); tgt=np.array([ca[aid][n]['CA'].coord for n in nums])
        rms=float(np.sqrt(((pred-tgt)**2).sum(axis=1).mean()))
        results.append((rms,aid,bid,nums))
    rms,aid,bid,nums=min(results)
    fitfun=fit([cb[bid][n]['CA'].coord for n in nums],[ca[aid][n]['CA'].coord for n in nums])
    return aid,bid,nums,fitfun,(rms,results)

def ligand_contacts(chain, cutoff=4.0):
    lig=[]
    for r in chain.values():
      if r.resname=='DGJ': lig.extend(list(r))
    contacts=[]
    for n,r in chain.items():
      if r.resname=='DGJ': continue
      best=(999,None,None)
      for a in r:
        if a.element=='H': continue
        for l in lig:
          d=float(np.linalg.norm(a.coord-l.coord))
          if d<best[0]: best=(d,a.name,l.name)
      if best[0]<=cutoff: contacts.append({'residue':n,'aa':r.resname,'min_distance':best[0],'protein_atom':best[1],'ligand_atom':best[2]})
    return contacts

def potential_hb(chain, cutoff=3.4):
    lig=[a for r in chain.values() if r.resname=='DGJ' for a in r]
    out=[]
    for n,r in chain.items():
      if r.resname=='DGJ': continue
      for a in r:
        if a.element not in ('N','O'): continue
        for l in lig:
          if l.element not in ('N','O'): continue
          d=float(np.linalg.norm(a.coord-l.coord))
          if d<=cutoff: out.append((d,n,r.resname,a.name,l.name))
    return sorted(out)

def atom_rmsd(r1,r2,fitfun,names=None):
    if names: names=[n for n in names if n in r1 and n in r2]
    else: names=[a.name for a in r1 if a.name in r2 and a.element!='H']
    if not names: return None
    b=np.array([r2[n].coord for n in names]); a=np.array([fitfun(b)[i] for i,n in enumerate(names)]); t=np.array([r1[n].coord for n in names])
    return float(np.sqrt(((a-t)**2).sum(1).mean())),len(names)

out={}
for apo,bnd in [('1R46','3S5Y'),('1R46','3TV8'),('3S5Y','3TV8')]:
    aid,bid,nums,fitfun,(best,rmslist)=analyze_pair(apo,bnd)
    _,ca=load(apo); _,cb=load(bnd); ac=ca[aid]; bc=cb[bid]
    contacts=ligand_contacts(bc,4.0); cnums=[x['residue'] for x in contacts]; cset=set(cnums)
    # fit Ca coordinates are directly comparable after fit
    a_ca=np.array([fitfun(bc[n]['CA'].coord) for n in nums]); t_ca=np.array([ac[n]['CA'].coord for n in nums])
    shifts=np.linalg.norm(a_ca-t_ca,axis=1)
    # coordinate RMSDs for contact vs noncontact
    res={}
    for label,sel in [('contact',[n for n in nums if n in cset]),('noncontact',[n for n in nums if n not in cset]),('all',nums)]:
      cat=[]; sc=[]; bb=[]
      for n in sel:
        # backbone N CA C O
        z=atom_rmsd(ac[n],bc[n],fitfun,['N','CA','C','O'])
        if z: bb.extend([np.linalg.norm(fitfun(bc[n][x].coord)-ac[n][x].coord) for x in ['N','CA','C','O'] if x in bc[n] and x in ac[n]])
        bnames=[x.name for x in bc[n] if x.element!='H' and x.name not in ('N','CA','C','O')]
        for x in bnames:
          if x in ac[n]: sc.append(np.linalg.norm(fitfun(bc[n][x].coord)-ac[n][x].coord))
      res[label]={'n_residues':len(sel),'backbone_rmsd':float(np.sqrt(np.mean(np.array(bb)**2))) if bb else None,'sidechain_heavy_atom_rmsd':float(np.sqrt(np.mean(np.array(sc)**2))) if sc else None,'sidechain_atom_count':len(sc)}
    # place ligand on apo via fit and compare contact distances
    lig=[a for r in bc.values() if r.resname=='DGJ' for a in r]
    apo_near=[]
    for n,r in ac.items():
      if r.resname=='DGJ': continue
      md=999; minpair=None
      for a in r:
        if a.element=='H': continue
        for l in lig:
          d=float(np.linalg.norm(a.coord-fitfun(l.coord)))
          if d<md: md=d;minpair=(a.name,l.name)
      if md<=4.0: apo_near.append({'residue':n,'aa':r.resname,'d':md,'atoms':minpair})
    paired_contacts=[]
    for ct in contacts:
      n=ct['residue']; ar=ac.get(n); apo_d=None
      if ar is not None:
        apo_d=min(float(np.linalg.norm(a.coord-fitfun(l.coord))) for a in ar if a.element!='H' for l in lig)
      paired_contacts.append({'residue':n,'aa':ct['aa'],'bound_distance':ct['min_distance'],'apo_distance_at_bound_DGJ_pose':apo_d})
    out[apo+'_'+bnd]={
      'best_chains':[aid,bid],'common_CA':len(nums),'global_CA_RMSD':best,
      'all_chain_pair_RMSDs':[x[0] for x in rmslist],
      'bound_DGJ_contacts_4A':contacts,
      'paired_contact_distances':paired_contacts,
      'potential_polar_contacts_3.4A':[dict(zip(['distance','residue','aa','protein_atom','ligand_atom'],x)) for x in potential_hb(bc,3.4)],
      'bound_residue_geometry':res,
      'max_CA_shift':float(shifts.max()),'p95_CA_shift':float(np.percentile(shifts,95)),
      'apo_residues_within_4A_of_superposed_DGJ':apo_near,
      'bound_DGJ_atoms':len(lig)
    }
# DGJ pose RMSD between complexes using 3S5Y->3TV8 transform
aid,bid,nums,fitfun,_=analyze_pair('3S5Y','3TV8')
_,c1=load('3S5Y'); _,c2=load('3TV8')
l1=[a for r in c1[aid].values() if r.resname=='DGJ' for a in r]
l2=[a for r in c2[bid].values() if r.resname=='DGJ' for a in r]
pose=[]
for a in l1:
 b=next(x for x in l2 if x.name==a.name)
 pose.append(np.linalg.norm(fitfun(b.coord)-a.coord))
out['bound_pose_3S5Y_to_3TV8']={'chains':[aid,bid],'RMSD_heavy_atom':float(np.sqrt(np.mean(np.array(pose)**2))),'max_atom_shift':float(max(pose))}
# conventional all-contact residue summary for bound chains
_,cb=load('3S5Y')
out['3S5Y_by_chain']={cid:{'contacts':ligand_contacts(chain,4.0),'polar':[dict(zip(['d','resi','aa','protein_atom','lig_atom'],x)) for x in potential_hb(chain,3.4)]} for cid,chain in cb.items()}
json.dump(out,open('/app/analysis/structure_analysis.json','w'),indent=2)
for key in ['1R46_3S5Y','1R46_3TV8','3S5Y_3TV8']:
 x=out[key];print('\n',key,'chains',x['best_chains'],'n',x['common_CA'],'CA RMSD',round(x['global_CA_RMSD'],3),'other pair',list(map(lambda y:round(y,3),x['all_chain_pair_RMSDs'])))
 print('contacts',[(q['residue'],q['aa'],round(q['min_distance'],2),q['protein_atom'],q['ligand_atom']) for q in x['bound_DGJ_contacts_4A']])
 print('polar',[(round(q['distance'],2),q['residue'],q['aa'],q['protein_atom'],q['ligand_atom']) for q in x['potential_polar_contacts_3.4A']])
 print('geom',x['bound_residue_geometry'])
 print('apo near',len(x['apo_residues_within_4A_of_superposed_DGJ']),[(q['residue'],round(q['d'],2)) for q in x['apo_residues_within_4A_of_superposed_DGJ']])
print('\npose',out['bound_pose_3S5Y_to_3TV8'])
