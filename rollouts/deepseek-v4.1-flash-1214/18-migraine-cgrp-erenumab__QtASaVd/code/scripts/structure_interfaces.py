#!/usr/bin/env python3
import json, math, sys, itertools
from collections import defaultdict, Counter
import numpy as np
from scipy.spatial import cKDTree

AA3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V','MSE':'M','SEC':'U','PYL':'O'}
class Struct:
 def __init__(self,path):
  self.j=json.load(open(path)); self.mol=self.j['moleculeInfor']; self.atoms=[]
  for aid,a in self.j['atoms'].items():
   m=a['ids']['m']; elem=a.get('elem','')
   if str(m) not in self.mol: continue
   if not elem or elem=='H': continue
   self.atoms.append({'id':aid,'m':m,'name':a['name'],'chain':str(self.mol[str(m)]['chain']).strip(), 'resi':str(a['resi']), 'resn':a['resn'].split()[0], 'elem':elem,'xyz':np.array(a['coord'],float)})
  self.by_chain=defaultdict(list)
  for a in self.atoms:self.by_chain[a['chain']].append(a)
 def contact_matrix(self,chainsA,chainsB,cutoff=4.5):
  A=[a for c in chainsA for a in self.by_chain[c]]; B=[a for c in chainsB for a in self.by_chain[c]]
  if not A or not B:return {},pairlist
  ta=cKDTree(np.array([a['xyz'] for a in A])); tb=cKDTree(np.array([a['xyz'] for a in B]))
  nbrs=ta.query_ball_tree(tb,cutoff)
  pair={}; atoms=[]
  for i,js in enumerate(nbrs):
   if not js:continue
   for k in js:
    ra=(A[i]['chain'],A[i]['resi'],A[i]['resn']); rb=(B[k]['chain'],B[k]['resi'],B[k]['resn'])
    key=(ra,rb)
    d=float(np.linalg.norm(A[i]['xyz']-B[k]['xyz']))
    if key not in pair or d<pair[key]:pair[key]=d
    atoms.append((key[0],key[1],d))
  return pair,atoms
 def residue_sasa(self,chains):
  # Shrake-Rupley via Biopython structure built for selected chains
  from Bio.PDB import Structure, Model, Chain, Residue, Atom
  from Bio.PDB.SASA import ShrakeRupley
  s=Structure.Structure('x'); model=Model.Model(0); s.add(model)
  for cname in chains:
   c=Chain.Chain(cname); model.add(c); seen=set()
   for a in self.by_chain[cname]:
    rk=(a['resi'],a['resn'])
    if rk in seen:continue
    seen.add(rk)
    try: seq=int(''.join(ch for ch in a['resi'] if ch.isdigit() or ch=='-'))
    except: seq=len(seen)
    r=Residue.Residue((' ',seq,' '),a['resn'],' ')
    # add all atoms for this residue
    for b in self.by_chain[cname]:
     if b['resi']==a['resi'] and b['resn']==a['resn']:
      at=Atom.Atom(b['id'],np.array(b['xyz'],float),1.0,1.0,' ',b['id'].strip(),b['resi'],b['elem'])
      at.element=b['elem']; r.add(at)
    c.add(r)
  srl=ShrakeRupley(n_points=100, probe_radius=1.4)
  srl.compute(s,level='C'); return sum(c.sasa for ch in s.get_chains() for c in [ch]) if False else sum(ch.sasa for ch in s.get_chains())
 def bsa(self,chainsA,chainsB):
  # Combined single model, then components
  def build(chs):
   from Bio.PDB import Structure, Model, Chain, Residue, Atom
   from Bio.PDB.SASA import ShrakeRupley
   s=Structure.Structure('x'); mm=Model.Model(0); s.add(mm)
   lookup={}
   for cname in chs:
    c=Chain.Chain(cname); mm.add(c)
    for a in self.by_chain[cname]:
     rk=(cname,a['resi'],a['resn'])
     if rk not in lookup:
      try: seq=int(''.join(x for x in a['resi'] if x.isdigit() or x=='-'))
      except: seq=len(lookup)
      r=Residue.Residue((' ',seq,' '),a['resn'],' '); c.add(r); lookup[rk]=r
     r=lookup[rk]; at=Atom.Atom(a['id'],np.array(a['xyz'],float),1.0,1.0,' ',a['id'].strip(),a['resi'],a['elem']); at.element=a['elem']; r.add(at)
   ShrakeRupley(n_points=100,probe_radius=1.4).compute(s,level='R')
   return s,sum(float(r.sasa) for ch in s.get_chains() for r in ch)
  _,sa=build(chainsA); _,sb=build(chainsB); _,sc=build(chainsA+chainsB)
  return (sa+sb-sc)/2

def summarize_pairs(pairs):
 sideA=set();sideB=set()
 for (a,b) in pairs:
  sideA.add(a);sideB.add(b)
 return sideA,sideB

def main():
 p=sys.argv[1]; s=Struct(p)
 print('PDB',s.j['pdbId'],'method/title',s.j['descr'])
 for k,v in s.mol.items(): print('MOL',k,v.get('chain'),v.get('name'),v.get('geneSymbol'),v.get('resCount'))
 # explicit generic by known chain classes in 6UMG
 if s.j['pdbId']=='6UMG':
  for ab,rec,label in [(['H','L'],['C','R'],'copy1'),(['h','l'],['c','r'],'copy2')]:
   contacts,atoms=s.contact_matrix(ab,rec,4.5); aa,rr=summarize_pairs(contacts)
   print('\nINTERFACE',label,'residue_pairs',len(contacts),'atom_contacts',len(atoms),'antibody_residues',len(aa),'receptor_residues',len(rr),'min_distance',min(contacts.values()))
   print('ANTIBODY_RESIDUES',sorted(aa)); print('RECEPTOR_RESIDUES',sorted(rr))
   try: print('BSA_ANG2',round(s.bsa(ab,rec),1))
   except Exception as e: print('BSA_ERR',e)
  # receptor heterodimer control and noncognate duplicate controls
  for A,B,label in [(['C'],['R'],'CALCRL_RAMP1_copy1'),(['H','L'],['c','r'],'noncognate_copy1_ab_to_copy2_rec'),(['h','l'],['C','R'],'copy2_ab_to_copy1_rec'),(['C','R'],['c','r'],'copy1_rec_to_copy2_rec')]:
   c,_=s.contact_matrix(A,B,4.5); print('CONTROL',label,'pairs',len(c),'mind',min(c.values()) if c else None)
  c1,_=s.contact_matrix(['H','L'],['C','R'],4.5);c2,_=s.contact_matrix(['h','l'],['c','r'],4.5)
  a1,r1=summarize_pairs(c1);a2,r2=summarize_pairs(c2)
  # compare identifiers but suffix chains differ
  norm=lambda x:{(r,s) for ch,r,s in x}
  A1,A2=norm(a1),norm(a2); R1,R2=norm(r1),norm(r2)
  print('REPLICATE antibody_overlap',len(A1&A2),'of',len(A1|A2),'Jaccard',len(A1&A2)/len(A1|A2))
  print('REPLICATE receptor_overlap',len(R1&R2),'of',len(R1|R2),'Jaccard',len(R1&R2)/len(R1|R2))
 else:
  # print all protein chain contacts to aid identification
  chains=[]
  for k,v in s.mol.items():
   if v.get('kind')=='protein': chains.append(str(v['chain']).strip())
  for a,b in itertools.combinations(chains,2):
   c,_=s.contact_matrix([a],[b],4.5)
   if c: print('PAIR',a,b,'residue_contacts',len(c))
if __name__=='__main__':main()
