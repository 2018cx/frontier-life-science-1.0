#!/usr/bin/env python3
import sys, numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0,'/app/analysis/scripts')
from structure_interfaces import Struct

def kabsch(P,Q):
    pc=P.mean(0); qc=Q.mean(0); H=(P-pc).T@(Q-qc); U,S,Vt=np.linalg.svd(H); R=Vt.T@U.T
    if np.linalg.det(R)<0: Vt[-1]*=-1; R=Vt.T@U.T
    t=qc-pc@R.T
    rms=np.sqrt(np.mean(np.sum(((P@R.T+t)-Q)**2,axis=1)))
    return R,t,rms

def resmap(s,chain):
    out={}
    for a in s.by_chain[chain]:
        if a['name'].strip().upper()=='CA':out[(a['resi'],a['resn'])]=a['xyz']
    return out

def contact(A,B,cut):
    if not A or not B:{}
    ta=cKDTree(np.array([x[-1] for x in A])); tb=cKDTree(np.array([x[-1] for x in B]))
    nb=ta.query_ball_tree(tb,cut); pairs=set(); atompairs=0
    for i,js in enumerate(nb):
        for j in js:pairs.add((A[i][:3],B[j][:3]));atompairs+=1
    return pairs,atompairs

u=Struct('/app/analysis/data/pdb/6UMG_coordinates.json')
g=Struct('/app/analysis/data/pdb/6E3Y_coordinates.json')
# map 6UMG receptor residues to same-numbered residues in 6E3Y receptor chains
maps=[(resmap(u,'C'),resmap(g,'R'),'CALCRL'),(resmap(u,'R'),resmap(g,'E'),'RAMP1')]
P=[];Q=[];parts={}
for a,b,name in maps:
    keys=[k for k in a if k in b]
    pa=np.array([a[k] for k in keys]);qb=np.array([b[k] for k in keys])
    P.extend(pa);Q.extend(qb);parts[name]=(pa,qb,keys)
P=np.array(P);Q=np.array(Q);R,t,rms=kabsch(P,Q)
print('ALIGNMENT common_CA',len(P),'overall_RMSD_A',round(rms,3))
for name,(p,q,keys) in parts.items():
    rr=np.sqrt(np.mean(np.sum(((p@R.T+t)-q)**2,axis=1)))
    print('SUBUNIT',name,'common_CA',len(keys),'RMSD_A',round(rr,3),'residue_first_last',keys[0][0],keys[-1][0])
# transform antibody atoms; CGRP is chain P in 6E3Y
ab=[];pr=[]
for ch in ['H','L']:
 for a in u.by_chain[ch]:ab.append((ch,a['resi'],a['resn'],R@a['xyz']+t))
for a in g.by_chain['P']:pr.append(('P',a['resi'],a['resn'],a['xyz']))
for cut in [3.0,4.0,4.5]:
 pairs,ap=contact(ab,pr,cut);ar={x[0] for x in pairs};cr={x[1] for x in pairs}
 print('STERIC antibody_vs_CGRP cutoff',cut,'atom_pairs',ap,'residue_pairs',len(pairs),'antibody_residues',len(ar),'CGRP_residues',len(cr))
# Controls to unrelated chains in aligned 6E3Y
for ch in ['A','B','G','N']:
 other=[]
 for a in g.by_chain[ch]:other.append((ch,a['resi'],a['resn'],a['xyz']))
 pairs,ap=contact(ab,other,4.0)
 print('CONTROL antibody_vs_6E3Y_'+ch,'atom_pairs',ap,'residue_pairs',len(pairs))
