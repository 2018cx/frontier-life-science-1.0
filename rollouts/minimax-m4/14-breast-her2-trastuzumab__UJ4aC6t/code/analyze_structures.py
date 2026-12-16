#!/usr/bin/env python3
"""Coordinate-level analysis of trastuzumab/HER2 structures.
No literature conclusion is used: chain assignments come from SAbDab2 annotations,
then all contact and burial statistics are calculated from coordinates."""
import os, json, copy, csv
import numpy as np, pandas as pd
from Bio.PDB import MMCIFParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils import seq1
from Bio.Align import PairwiseAligner

BASE='/app/analysis'; PDB=os.path.join(BASE,'pdb')
# chain assignments from SAbDab2 API records (saved in sabdab_structure_metadata.json)
ASSIGN={
 '1N8Z':{'ab':['A','B'],'her2':['C']},
 '6BGT':{'ab':['A','B'],'her2':['C']},
 '6OGE':{'ab':['D','E'],'her2':['A']},
 '7MN8':{'ab':['C','D'],'her2':['B']},
 '8PWH':{'ab':['A','B'],'her2':['E']},
 '8Q6J':{'ab':['A','B'],'her2':['E']},
}
# SAbDab2 chain-type records (for traceability)
META={
 '1N8Z':{'method':'X-ray diffraction','resolution':2.52,'ab_name':'Herceptin Fab','her2_name':'Receptor protein-tyrosine kinase erbB-2'},
 '6BGT':{'method':'X-ray diffraction','resolution':2.70,'ab_name':'Trastuzumab Fab mutant','her2_name':'Receptor tyrosine-protein kinase erbB-2'},
 '6OGE':{'method':'electron microscopy','resolution':4.36,'ab_name':'Trastuzumab Fab','her2_name':'Receptor tyrosine-protein kinase erbB-2'},
 '7MN8':{'method':'electron microscopy','resolution':3.45,'ab_name':'Trastuzumab Fab','her2_name':'Receptor tyrosine-protein kinase erbB-2'},
 '8PWH':{'method':'electron microscopy','resolution':3.17,'ab_name':'Trastuzumab Fab','her2_name':'Receptor tyrosine-protein kinase erbB-2'},
 '8Q6J':{'method':'electron microscopy','resolution':3.30,'ab_name':'Trastuzumab Fab','her2_name':'Receptor tyrosine-protein kinase erbB-2'},
}
AA3=set(['ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE','LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL'])

def residues(chain):
    out=[]
    for r in chain:
        if r.id[0]==' ' and r.resname in AA3:
            # choose first altloc atom; coordinates are retained
            out.append(r)
    return out

def seq(chain):
    return ''.join(seq1(r.resname) for r in residues(chain))

def atoms(reslist):
    out=[]
    for r in reslist:
        for a in r:
            if a.element!='H' and a.coord is not None:
                out.append((r,a))
    return out

def chain_structure(model, chain_ids, keep_hetero=False):
    s=copy.deepcopy(model)
    for c in list(s):
        if c.id not in chain_ids:
            s.detach_child(c.id)
        else:
            for r in list(c):
                if not keep_hetero and not (r.id[0]==' ' and r.resname in AA3): c.detach_child(r.id)
    return s

def sasa(model, chain_ids):
    s=chain_structure(model,chain_ids)
    ShrakeRupley(n_points=100).compute(s,level='A')
    return float(sum(a.sasa for c in s for r in c for a in r))

def contacts(model, ab_ids, her2_ids, cutoff=4.0):
    ab_res=[]; her2_res=[]
    for cid in ab_ids: ab_res += [(cid,r) for r in residues(model[cid])]
    for cid in her2_ids: her2_res += [(cid,r) for r in residues(model[cid])]
    aa=atoms([r for _,r in ab_res]); ha=atoms([r for _,r in her2_res])
    A=np.array([a.coord for _,a in aa]); H=np.array([a.coord for _,a in ha])
    # chunked distances
    pairs=[]
    for i in range(0,len(A),500):
        d=np.linalg.norm(A[i:i+500,None,:]-H[None,:,:],axis=2)
        ii,jj=np.where(d<=cutoff)
        for x,y in zip(ii,jj): pairs.append((i+int(x),int(y),float(d[x,y])))
    # residue pair minimum
    rp={}
    for i,j,dist in pairs:
        ar=aa[i][0]; hr=ha[j][0]
        key=((ar.get_parent().id,ar.id[1],ar.id[2],ar.resname),(hr.get_parent().id,hr.id[1],hr.id[2],hr.resname))
        if key not in rp or dist<rp[key]: rp[key]=dist
    ab_contacts=sorted(set(k[0] for k in rp)); her2_contacts=sorted(set(k[1] for k in rp))
    return {'atom_pairs':len(pairs),'residue_pairs':len(rp),'ab_residues':ab_contacts,'her2_residues':her2_contacts,'residue_pair_min':rp,'min_distance':min([p[2] for p in pairs]) if pairs else None}

def align_identity(a,b):
    al=PairwiseAligner(); al.mode='global'; al.match_score=1; al.mismatch_score=0; al.open_gap_score=-1; al.extend_gap_score=-0.5
    best=al.align(a,b)[0]
    # calculate exact matches over aligned positions
    matches=0; aligned=0
    for (sa,ea),(sb,eb) in zip(*best.aligned):
        for x,y in zip(range(sa,ea),range(sb,eb)):
            aligned+=1; matches+=a[x]==b[y]
    return matches/aligned if aligned else np.nan, aligned

# UniProt ERBB2 sequence
u=open(os.path.join(BASE,'uniprot_fasta')).read().splitlines(); useq=''.join(x.strip() for x in u if not x.startswith('>'))
# map residue numbering by sequence alignment; use first exact subsequence where possible
aligner=PairwiseAligner(); aligner.mode='global'; aligner.match_score=2; aligner.mismatch_score=-1; aligner.open_gap_score=-2; aligner.extend_gap_score=-0.5
rows=[]; contact_rows=[]; seq_rows=[]
for pid,cfg in ASSIGN.items():
    parser=MMCIFParser(QUIET=True); st=parser.get_structure(pid,os.path.join(PDB,pid+'.cif')); model=st[0]
    ab_ids=cfg['ab']; her2_ids=cfg['her2']
    # chain sequences and identities vs 1N8Z
    for cid in ab_ids+her2_ids:
        s=seq(model[cid]); seq_rows.append({'pdb':pid,'chain':cid,'length':len(s),'sequence':s})
    # contact at 4A and 5A
    c4=contacts(model,ab_ids,her2_ids,4.0); c5=contacts(model,ab_ids,her2_ids,5.0)
    # SASA
    sab=sasa(model,ab_ids); sh=sasa(model,her2_ids); sc=sasa(model,ab_ids+her2_ids)
    # map HER2 contact residues to UniProt via alignment of chain sequence
    hseq=''.join(seq(model[c]) for c in her2_ids)
    aln=aligner.align(hseq,useq)[0]
    # build map from chain residue index to uniprot index using aligned blocks
    hres=[]
    for cid in her2_ids: hres += [(cid,r) for r in residues(model[cid])]
    hseq2=''.join(seq1(r.resname) for _,r in hres)
    aln2=aligner.align(hseq2,useq)[0]
    idxmap={}
    for (sa,ea),(sb,eb) in zip(*aln2.aligned):
        for x,y in zip(range(sa,ea),range(sb,eb)): idxmap[x]=y+1
    # contact rows at 4 A and 5 A
    for k,dist in c5['residue_pair_min'].items():
        abk,herk=k
        hi=[i for i,(cid,r) in enumerate(hres) if cid==herk[0] and r.id[1]==herk[1] and r.id[2]==herk[2]]
        hi=hi[0] if hi else None
        contact_rows.append({'pdb':pid,'ab_chain':abk[0],'ab_resnum':abk[1],'ab_resname':abk[3],'her2_chain':herk[0],'her2_resnum':herk[1],'her2_resname':herk[3],'uniprot_pos':idxmap.get(hi),'min_atom_distance_A':dist,'cutoff_A':5.0})
    for k,dist in c4['residue_pair_min'].items():
        abk,herk=k
        # find index in hres
        hi=[i for i,(cid,r) in enumerate(hres) if cid==herk[0] and r.id[1]==herk[1] and r.id[2]==herk[2]]
        hi=hi[0] if hi else None
        contact_rows.append({'pdb':pid,'ab_chain':abk[0],'ab_resnum':abk[1],'ab_resname':abk[3],'her2_chain':herk[0],'her2_resnum':herk[1],'her2_resname':herk[3],'uniprot_pos':idxmap.get(hi),'min_atom_distance_A':dist,'cutoff_A':4.0})
    rows.append({'pdb':pid,'method':META[pid]['method'],'resolution_A':META[pid]['resolution'],'ab_chains':','.join(ab_ids),'her2_chains':','.join(her2_ids),'ab_length':sum(len(residues(model[c])) for c in ab_ids),'her2_length':sum(len(residues(model[c])) for c in her2_ids),'atom_pairs_4A':c4['atom_pairs'],'residue_pairs_4A':c4['residue_pairs'],'ab_contact_residues_4A':len(c4['ab_residues']),'her2_contact_residues_4A':len(c4['her2_residues']),'min_distance_A':c4['min_distance'],'atom_pairs_5A':c5['atom_pairs'],'residue_pairs_5A':c5['residue_pairs'],'her2_contact_residues_5A':len(c5['her2_residues']),'sasa_ab':sab,'sasa_her2':sh,'sasa_complex':sc,'buried_sasa_A2':sab+sh-sc})
# sequence identities
seqdf=pd.DataFrame(seq_rows)
ref={r['chain']:r['sequence'] for _,r in seqdf[seqdf.pdb=='1N8Z'].iterrows()}
idrows=[]
for _,r in seqdf.iterrows():
    # compare to same chain class (A/D/C light, B/E/D heavy, HER2 C/A/B)
    typ='light' if r['chain'] in ['A','D','C'] and r['pdb'] in ['1N8Z','6BGT','6OGE','7MN8','8PWH','8Q6J'] and r['chain'] not in ['C'] else ('heavy' if r['chain'] in ['B','E','D'] else 'her2')
    # explicit mapping
    key=None
    if r['pdb']=='1N8Z': key={'A':'A','B':'B','C':'C'}[r['chain']]
    if r['pdb']=='6BGT': key={'A':'A','B':'B','C':'C'}[r['chain']]
    if r['pdb']=='6OGE': key={'D':'A','E':'B','A':'C'}[r['chain']]
    if r['pdb']=='7MN8': key={'C':'A','D':'B','B':'C'}[r['chain']]
    if r['pdb'] in ['8PWH','8Q6J']: key={'A':'A','B':'B','E':'C'}[r['chain']]
    if key:
        ident,nal=align_identity(r['sequence'],ref[key]); idrows.append({'pdb':r['pdb'],'chain':r['chain'],'reference_chain':key,'identity':ident,'aligned':nal,'length':r['length']})
pd.DataFrame(rows).to_csv(os.path.join(BASE,'structure_interface_summary.tsv'),sep='\t',index=False)
pd.DataFrame(contact_rows).to_csv(os.path.join(BASE,'structure_contacts_all_cutoffs.tsv'),sep='\t',index=False)
pd.DataFrame(contact_rows).query('cutoff_A==4.0').to_csv(os.path.join(BASE,'structure_contacts_4A.tsv'),sep='\t',index=False)
pd.DataFrame(idrows).to_csv(os.path.join(BASE,'structure_sequence_identity.tsv'),sep='\t',index=False)
print(pd.DataFrame(rows).to_string(index=False))
print('\nsequence identity')
print(pd.DataFrame(idrows).to_string(index=False))
print('\nHER2 contact residue overlap (UniProt positions)')
c=pd.DataFrame(contact_rows).query('cutoff_A==4.0')
for pid,g in c.groupby('pdb'):
 print(pid,sorted(set(g.uniprot_pos.dropna().astype(int)))[:100])
