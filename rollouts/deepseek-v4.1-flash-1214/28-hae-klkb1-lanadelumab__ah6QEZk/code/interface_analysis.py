from Bio.PDB import PDBParser, NeighborSearch, ShrakeRupley
from Bio.PDB.Atom import Atom
from Bio.PDB.Residue import Residue
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Structure import Structure
from copy import deepcopy
import json, math, itertools, os
AA3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
CAT={434:'H',483:'D',578:'S'}
SPEC={'4OGX':[('A',['H','L'])],'4OGY':[('A',['H','L']),('B',['M','N'])]}

def clean_selected(pdb, chains):
    s=Structure('x'); m=Model(0); s.add(m)
    for cid in chains:
        old=pdb[0][cid]; new=Chain(cid); m.add(new)
        for r in old:
            if r.resname not in AA3: continue
            nr=Residue(r.id,r.resname,r.segid); new.add(nr)
            for a in r:
                if a.altloc not in (' ','A'): continue
                nr.add(a.copy())
    return s

def atoms_of(pdb, chains, std=True):
    out=[]
    for cid in chains:
      for r in pdb[0][cid]:
        if std and r.resname not in AA3: continue
        for a in r:
          if a.altloc in (' ','A'): out.append((cid,r,a))
    return out

def contacts(pdb,ag,ab,cut=4.5):
    A=atoms_of(pdb,[ag]); B=atoms_of(pdb,ab)
    ns=NeighborSearch([x[2] for x in B])
    pairs=set(); agres=set(); abres=set(); mind={}
    for _,r,a in A:
      for a2 in ns.search(a.coord,cut):
        r2=a2.get_parent()
        d=float(a-a2)
        key=((r.id[1],r.resname),(r2.get_parent().get_parent().id,r2.id[1],r2.resname))
        if key not in mind or d<mind[key][0]: mind[key]=(d,a.name,a2.name)
        pairs.add(key); agres.add((r.id[1],r.resname)); abres.add((r2.id[1],r2.resname))
    return pairs,sorted(agres),sorted(abres),mind

def bsa(pdb,ag,ab,points=960):
    # compute by calculating isolated and complex SASA on all model atoms from selected residues
    full=clean_selected(pdb,[ag]+ab)
    whole=deepcopy(full); whole[0].child_dict={}
    for c in full[0]:
      whole[0].add(deepcopy(c))
    for obj in (full,whole): ShrakeRupley(n_points=points).compute(obj,level='R')
    def total(obj): return sum(r.sasa for c in obj[0] for r in c)
    # isolate antigen vs Fab by calling separately, not from complex mutated object
    sa=clean_selected(pdb,[ag]); sb=clean_selected(pdb,ab)
    for obj in (sa,sb): ShrakeRupley(n_points=points).compute(obj,level='R')
    a0=total(sa); b0=total(sb); c=total(full)
    total_bsa=a0+b0-c
    return {'sasa_antigen_isolated':a0,'sasa_fab_isolated':b0,'sasa_complex':c,'total_bsa':total_bsa,'bsa_per_interface_side':total_bsa/2,'antigen_side_bsa':a0-(c-b0),'fab_side_bsa':b0-(c-a0)}

results={}
for pdbid,specs in SPEC.items():
 pdb=PDBParser(QUIET=True).get_structure(pdbid,f'/app/analysis/raw/pdb/{pdbid}.pdb')
 for ag,ab in specs:
  key=f'{pdbid}:{ag}'
  pc,ar,abr,mind=contacts(pdb,ag,ab,4.5)
  pc5,_,_,_=contacts(pdb,ag,ab,5.0)
  # residues of KLKB1 in contact, and min Fab distance for catalytic residues
  fabats=atoms_of(pdb,ab)
  catd={}
  for n,aa in CAT.items():
   r=pdb[0][ag][(' ',n,' ')] if (' ',n,' ') in pdb[0][ag] else None
   if r is None: catd[n]=None; continue
   ds=[]
   for a in r:
    if a.altloc in (' ','A'): ds += [float(a-b[2]) for b in fabats]
   catd[n]=min(ds) if ds else None
  # count catalytic triad within 8A of antibody
  res={'pdb':pdbid,'antigen_chain':ag,'fab_chains':ab,'cutoff_4p5':4.5,'atomic_pairs_4p5':len(pc),'antigen_contact_residues_4p5':[x[0] for x in ar],'fab_contact_residues_4p5':[x[0] for x in abr],'atomic_pairs_5p0':len(pc5),'catalytic_triad_min_distance_to_fab':catd,'bsa':bsa(pdb,ag,ab),'closest_contacts':sorted([{'ag':k[0],'fab':k[1],'distance':round(v[0],3),'ag_atom':v[1],'fab_atom':v[2]} for k,v in mind.items()],key=lambda x:x['distance'])[:25]}
  results[key]=res
json.dump(results,open('/app/analysis/processed/interface_results.json','w'),indent=2)
print(json.dumps(results,indent=2))
