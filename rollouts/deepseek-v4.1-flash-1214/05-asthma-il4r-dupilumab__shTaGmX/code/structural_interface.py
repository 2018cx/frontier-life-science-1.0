import json,sys
import numpy as np
from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.Align import PairwiseAligner
from scipy.spatial import cKDTree

AA3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
u=json.load(open('/app/analysis/P24394.json'))['sequence']['value']

def chain_residues(chain):
    out=[]
    for r in chain.get_residues():
        if r.id[0]==' ' and r.resname in AA3:
            atoms=[a for a in r.get_atoms() if a.element!='H' and a.element!='D']
            if atoms:out.append((r,atoms))
    return out

def map_to_uniprot(res):
    seq=''.join(AA3[r.resname] for r,_ in res)
    al=PairwiseAligner();al.mode='global';al.match_score=2;al.mismatch_score=-1;al.open_gap_score=-8;al.extend_gap_score=-0.5
    a=al.align(seq,u)[0]
    # aligned gives blocks of indices for both strings
    mp={}
    for (s0,s1),(t0,t1) in zip(a.aligned[0],a.aligned[1]):
        for k in range(s1-s0):mp[s0+k]=t0+k+1
    return mp

def contacts(chain1,chain2,cut=4.5):
    r1=chain_residues(chain1);r2=chain_residues(chain2)
    c2=[];meta2=[]
    for r,ats in r2:
      for x in ats:c2.append(x.coord);meta2.append((r,x))
    tree=cKDTree(np.array(c2));pairs=[]
    for r1obj,ats in r1:
      best=(999,None)
      for x in ats:
        dist,ix=tree.query(x.coord,k=1)
        if dist<best[0]:best=(dist,meta2[ix][0])
      if best[0]<=cut:pairs.append((r1obj,best[1],float(best[0])))
    return pairs

def analyze(path):
    s=MMCIFParser(QUIET=True).get_structure('x',path)[0]
    return {c.id:c for c in s}

sets={}
settings=[('6wgl','C',['A','B'],['dupilumab_heavy','dupilumab_light']),('1iar','B',['A'],['il4']),('3bpo','B',['A'],['il13'])]
for fn,rec,parts,names in settings:
 cs=analyze('/app/analysis/'+fn+'.cif'); rr=chain_residues(cs[rec]);mp=map_to_uniprot(rr)
 allpairs=[]
 for p,n in zip(parts,names):
  for a,b,d in contacts(cs[rec],cs[p]): allpairs.append((a,b,d,n))
 byres={}
 for a,b,d,n in allpairs:
  key=(a.resname,a.id[1],mp.get(rr.index(next(x for x in rr if x[0] is a))))
  byres[key]=min(byres.get(key,999),d)
 sets[fn]=byres
 print(fn,'receptor chain',rec,'contacts',len(byres),'residues',sum(1 for n in names if True),'pairs',len(allpairs),'cutoff 4.5')
 print(sorted([(v[2],k[0],k[1],round(d,3),[x[3] for x in allpairs if x[0] is next(z[0] for z in rr if z[0].resname==k[0] and z[0].id[1]==k[1])][:3]) for k,v in byres.items() if False]))
 with open('/app/analysis/interface_'+fn+'.tsv','w') as f:
  f.write('pdb\tuniprot_pos\tpdb_resnum\tresname\tmin_distance_A\tpartners\n')
  for (resn,pdbnum,upos),d in sorted(byres.items(),key=lambda x:(x[0][2] or 9999)):
   partners=','.join(sorted(set(x[3] for x in allpairs if x[0].resname==resn and x[0].id[1]==pdbnum)))
   f.write(f'{fn}\t{upos}\t{pdbnum}\t{resn}\t{d:.3f}\t{partners}\n')
json.dump({k:{str(kk):vv for kk,vv in v.items()} for k,v in sets.items()},open('/app/analysis/interfaces.json','w'),indent=2)
