#!/usr/bin/env python3
import os,numpy as np,pandas as pd
from Bio.PDB import PDBParser,Superimposer,NeighborSearch
from Bio.Align import PairwiseAligner,substitution_matrices
from Bio.Data import PDBData
from Bio.SeqUtils import seq1
p1=PDBParser(QUIET=True).get_structure('cox1','/app/data/raw/1EQG.pdb')[0]
p2=PDBParser(QUIET=True).get_structure('cox2','/app/data/raw/4PH9.pdb')[0]
c1=p1['A'];c2=p2['A']
# Standard protein residues
std=set(PDBData.protein_letters_3to1)
r1=[r for r in c1 if r.id[0]==' ' and r.resname in std]
r2=[r for r in c2 if r.id[0]==' ' and r.resname in std]
s1=''.join(seq1(r.resname) for r in r1);s2=''.join(seq1(r.resname) for r in r2)
al=PairwiseAligner();al.mode='global';al.substitution_matrix=substitution_matrices.load('BLOSUM62');al.open_gap_score=-10;al.extend_gap_score=-0.5
a=al.align(s1,s2)[0]
i=j=0;mapping12={};mapping21={};paired=[]
for x,y in zip(str(a[0]),str(a[1])):
    if x!='-' and y!='-':mapping12[i]=j;mapping21[j]=i;paired.append((i,j))
    if x!='-':i+=1
    if y!='-':j+=1
ident=sum(s1[ii]==s2[jj] for ii,jj in paired)/len(paired)
# Protein superposition on aligned CA atoms
atoms1=[];atoms2=[]
for ii,jj in paired:
    if 'CA' in r1[ii] and 'CA' in r2[jj]:atoms1.append(r1[ii]['CA']);atoms2.append(r2[jj]['CA'])
sup=Superimposer();sup.set_atoms(atoms1,atoms2)
print('chain A standard residues',len(r1),len(r2),'aligned identity',round(ident,4),'aligned pairs',len(paired),'CA RMSD after fit',round(sup.rms,3))
# ligand chain A
l1=[r for r in c1 if r.resname=='IBP'][0]; l2=[r for r in c2 if r.resname=='IBP'][0]
def contacts(chain,residue,cut=4.0):
    patoms=[at for at in chain.get_atoms() if at.get_parent().id[0]==' ' and at.element!='H']
    lig=[at for at in residue.get_atoms() if at.element!='H']
    ns=NeighborSearch(patoms)
    best={};pair_rows=[]
    for la in lig:
        for pa in ns.search(la.coord,cut):
            pr=pa.get_parent();key=(pr.resname,pr.id[1],pr.id[2])
            d=float(np.linalg.norm(la.coord-pa.coord))
            if key not in best or d<best[key][0]:best[key]=(d,la.name,pa.name)
            pair_rows.append({'lig_atom':la.name,'protein_res':f'{pr.resname}{pr.id[1]}','protein_atom':pa.name,'distance_A':d})
    return best,pd.DataFrame(pair_rows)
b1,pr1=contacts(c1,l1);b2,pr2=contacts(c2,l2)
# Contact standardized positions and variation
c1idx={k for k in range(len(r1)) if (r1[k].resname,r1[k].id[1],r1[k].id[2]) in b1}
c2idx={k for k in range(len(r2)) if (r2[k].resname,r2[k].id[1],r2[k].id[2]) in b2}
c1pos={mapping12[k] for k in c1idx if k in mapping12}; c2pos=c2idx
shared=sorted((c1pos|c2pos))
contact_rows=[]
for pos in shared:
    k1=mapping21[pos];k2=pos
    kk1=(r1[k1].resname,r1[k1].id[1],r1[k1].id[2]);kk2=(r2[k2].resname,r2[k2].id[1],r2[k2].id[2])
    contact_rows.append({'aligned_pos':pos,'cox1_res':f'{r1[k1].resname}{r1[k1].id[1]}','cox2_res':f'{r2[k2].resname}{r2[k2].id[1]}','cox1_min_A':b1.get(kk1,(np.nan,))[0],'cox2_min_A':b2.get(kk2,(np.nan,))[0],'sequence_identical':r1[k1].resname==r2[k2].resname})
cr=pd.DataFrame(contact_rows)
print('contacts <=4A chain A (by residue): COX1',len(b1),'COX2',len(b2),'shared aligned positions',len(c1pos&c2pos),'union',len(c1pos|c2pos),'Jaccard',round(len(c1pos&c2pos)/len(c1pos|c2pos),3))
print('\nContact-union residues and nearest distances:')
print(cr.to_string(index=False))
# ligand pose RMSD after protein superposition, matching atom names
by1={at.name:at for at in l1.get_atoms() if at.element!='H'};by2={at.name:at for at in l2.get_atoms() if at.element!='H'}
common=sorted(set(by1)&set(by2));coords1=np.array([by1[n].coord for n in common]);coords2=np.array([by2[n].coord for n in common]);coords2=coords2@sup.rotran[0]+sup.rotran[1]
lig_rmsd=float(np.sqrt(np.mean(np.sum((coords1-coords2)**2,axis=1))))
print('ligand heavy atoms',len(by1),len(by2),'matched',len(common),'pose RMSD after protein fit',round(lig_rmsd,3))
# Polar contacts and heme/active site distances
for name,chain,lig,bs in [('COX1',c1,l1,b1),('COX2',c2,l2,b2)]:
    print('\n',name,'IBP atoms',len([a for a in lig if a.element!='H']),'occupancy',sorted(set(round(a.occupancy,3) for a in lig)),'B mean',round(np.mean([a.bfactor for a in lig]),2))
    polar=[]
    for la in lig:
        if la.element not in ('O','N'):continue
        for at in chain.get_atoms():
            if at.get_parent().id[0]==' ' and at.element in ('O','N'):
                d=float(np.linalg.norm(la.coord-at.coord))
                if d<=3.5:polar.append((la.name,at.get_parent().resname,at.get_parent().id[1],at.name,round(d,2)))
    print('polar atom pairs <=3.5A',sorted(polar,key=lambda z:z[-1]))
    hemes=[r for r in chain if r.resname=='HEM']
    if hemes:
        fe=[a for a in hemes[0] if a.element=='FE']
        if fe:
            cen=np.mean([a.coord for a in lig if a.element!='H'],axis=0)
            print('ligand centroid to heme Fe A',round(float(np.linalg.norm(cen-fe[0].coord)),2))
    for rn in [120,355,385,523,524,530]:
        idx1=next((i for i,r in enumerate(r1) if r.id[0]==' ' and r.id[1]==rn),None)
        if idx1 is None: continue
        idx2=mapping12[idx1]
        rr1=r1[idx1]; rr2=r2[idx2]
        mins1=[(la.name,pa.name,round(float(np.linalg.norm(la.coord-pa.coord)),2)) for la in lig for pa in rr1]
        mins2=[(la.name,pa.name,round(float(np.linalg.norm(la.coord-pa.coord)),2)) for la in lig for pa in rr2]
        if name=='COX1': print('canonical',rr1.resname+str(rr1.id[1]),'COX2-aligned',rr2.resname+str(rr2.id[1]),'nearest',min(mins1,key=lambda z:z[2]))
        else: print('canonical',rr1.resname+str(rr1.id[1]),'COX2-pdb',rr2.resname+str(rr2.id[1]),'nearest',min(mins2,key=lambda z:z[2]))

# Cross-check contact residues in the human UniProt sequences and summarize both crystallographic chains
from Bio import SeqIO
h1=str(next(SeqIO.parse('/app/data/raw/PTGS1_human.fasta','fasta')).seq)
h2=str(next(SeqIO.parse('/app/data/raw/PTGS2_human.fasta','fasta')).seq)
def seqmap(sa,sb):
    aa=al.align(sa,sb)[0];mm={};ii=jj=0
    for xx,yy in zip(str(aa[0]),str(aa[1])):
        if xx!='-' and yy!='-':mm[ii]=jj
        if xx!='-':ii+=1
        if yy!='-':jj+=1
    return mm
p1h1=seqmap(s1,h1);p2h2=seqmap(s2,h2);h1h2=seqmap(h1,h2)
# Verify every humanized COX1 contact residue against aligned human COX2
human_rows=[]
for k in sorted(c1idx):
    h1i=p1h1[k];h2i=h1h2[h1i]
    human_rows.append({'canonical_pos':k,'ovine_COX1':r1[k].resname+str(r1[k].id[1]),'human_COX1':h1[h1i],'human_COX2_aligned':h2[h2i],'identical_human_isoforms':h1[h1i]==h2[h2i]})
hr=pd.DataFrame(human_rows);hr.to_csv('/app/analysis/tables/ibuprofen_human_contact_conservation.csv',index=False)
print('human mapped COX1-contact positions identical between human COX1 and COX2:',int(hr.identical_human_isoforms.sum()),'of',len(hr))
union_rows=[]
for pos in shared:
    k1=mapping21[pos];h1i=p1h1[k1];h2i=p2h2[pos]
    union_rows.append({'aligned_pos':pos,'ovine_COX1':r1[k1].resname+str(r1[k1].id[1]),'mouse_COX2':r2[pos].resname+str(r2[pos].id[1]),'human_COX1':h1[h1i],'human_COX2':h2[h2i],'identical_human_isoforms':h1[h1i]==h2[h2i]})
ur=pd.DataFrame(union_rows);ur.to_csv('/app/analysis/tables/ibuprofen_human_contact_union_conservation.csv',index=False)
print('human union contact positions identical between human COX1 and COX2:',int(ur.identical_human_isoforms.sum()),'of',len(ur))
# both protein chains in each structure
for label,struct in [('1EQG',p1),('4PH9',p2)]:
    for cid in ['A','B']:
        ch=struct[cid];ligs=[r for r in ch if r.resname=='IBP']
        if not ligs:continue
        bb,_=contacts(ch,ligs[0],4.0)
        print('contact-copy',label,cid,'IBP residues <=4.0 A',len(bb),sorted([f'{k[0]}{k[1]}' for k in bb]))

# Save tables and atomic contact detail
pd.concat([pr1.assign(entry='1EQG_COX1'),pr2.assign(entry='4PH9_COX2')]).sort_values(['entry','distance_A']).to_csv('/app/analysis/tables/ibuprofen_pdb_atom_contacts.csv',index=False)
cr.to_csv('/app/analysis/tables/ibuprofen_pdb_contact_residues.csv',index=False)
