#!/usr/bin/env python3
"""Coordinate-only interface analysis for antibody and protease complexes."""
import copy, json, math, os, sys
from collections import defaultdict
import numpy as np
import pandas as pd
from Bio.PDB import PDBParser, ShrakeRupley
from Bio.SeqUtils import seq1
from scipy.spatial import cKDTree

ROOT='/app/analysis'
parser=PDBParser(QUIET=True)

POS_ATOMS={('ARG',n) for n in ('NE','NH1','NH2')} | {('LYS','NZ')}
NEG_ATOMS={('ASP',n) for n in ('OD1','OD2')} | {('GLU',n) for n in ('OE1','OE2')}

def std_residues(chain):
    return [r for r in chain if r.id[0]==' ']

def heavy_atoms(res):
    return [a for a in res.get_atoms() if (a.element or a.get_name()[0]).upper()!='H']

def label(res):
    return f"{res.resname}:{res.id[1]}{res.id[2].strip()}"

def short(res):
    return f"{seq1(res.resname)}{res.id[1]}{res.id[2].strip()}"

def atom_element(a):
    e=(a.element or '').upper()
    if e: return e
    n=a.get_name().strip().upper()
    return n[0]

def residue_atoms(chain):
    out=[]
    for r in std_residues(chain):
        for a in heavy_atoms(r): out.append((r,a))
    return out

def contact_analysis(pdb, antigen_chains, partner_chains, cutoff=4.5, polar_cutoff=3.5, salt_cutoff=4.0):
    s=parser.get_structure(pdb, f'{ROOT}/{pdb}.pdb')
    m=s[0]
    ag=[a for c in antigen_chains for a in residue_atoms(m[c])]
    pt=[a for c in partner_chains for a in residue_atoms(m[c])]
    ag_xyz=np.array([a.coord for _,a in ag]); pt_xyz=np.array([a.coord for _,a in pt])
    tree=cKDTree(pt_xyz)
    res_pairs={}; atom_contacts=[]
    for i,(ra,aa) in enumerate(ag):
        idx=tree.query_ball_point(ag_xyz[i],cutoff)
        for j in idx:
            rb,ab=pt[j]; d=float(np.linalg.norm(ag_xyz[i]-pt_xyz[j]))
            key=(ra.id[1],ra.id[2],ra.resname,rb.get_parent().id,rb.id[1],rb.id[2],rb.resname)
            if key not in res_pairs or d<res_pairs[key][0]: res_pairs[key]=(d,ra,rb)
            atom_contacts.append((ra,aa,rb,ab,d))
    rows=[]
    for key,(d,ra,rb) in res_pairs.items():
        rows.append(dict(pdb=pdb,antigen_chain=ra.get_parent().id,antigen_res=short(ra),antigen_seq=ra.id[1],
                         partner_chain=rb.get_parent().id,partner_res=short(rb),partner_seq=rb.id[1],min_distance=d))
    rows=sorted(rows,key=lambda x:(x['antigen_chain'],x['antigen_seq'],x['partner_chain'],x['partner_seq']))
    # candidate polar contacts and salt bridges
    polar=[]; salts=[]
    for ra,aa,rb,ab,d in atom_contacts:
        ea,eb=atom_element(aa),atom_element(ab)
        if ea in ('N','O') and eb in ('N','O') and d<=polar_cutoff:
            polar.append(dict(pdb=pdb,antigen_chain=ra.get_parent().id,antigen_res=short(ra),antigen_atom=aa.get_name(),
                              partner_chain=rb.get_parent().id,partner_res=short(rb),partner_atom=ab.get_name(),distance=d))
        if (ra.resname,aa.get_name()) in POS_ATOMS and (rb.resname,ab.get_name()) in NEG_ATOMS and d<=salt_cutoff:
            salts.append(dict(pdb=pdb,antigen_chain=ra.get_parent().id,antigen_res=short(ra),antigen_atom=aa.get_name(),
                              partner_chain=rb.get_parent().id,partner_res=short(rb),partner_atom=ab.get_name(),distance=d,orientation='positive_antigen-negative_partner'))
        if (ra.resname,aa.get_name()) in NEG_ATOMS and (rb.resname,ab.get_name()) in POS_ATOMS and d<=salt_cutoff:
            salts.append(dict(pdb=pdb,antigen_chain=ra.get_parent().id,antigen_res=short(ra),antigen_atom=aa.get_name(),
                              partner_chain=rb.get_parent().id,partner_res=short(rb),partner_atom=ab.get_name(),distance=d,orientation='negative_antigen-positive_partner'))
    return pd.DataFrame(rows),pd.DataFrame(polar),pd.DataFrame(salts),atom_contacts

def protein_only_model(pdb, chain_ids):
    from Bio.PDB.Structure import Structure
    from Bio.PDB.Model import Model
    from Bio.PDB.Chain import Chain
    src=parser.get_structure(pdb, f'{ROOT}/{pdb}.pdb')[0]
    st=Structure(pdb); model=Model(0); st.add(model)
    for cid in chain_ids:
        ch=Chain(cid)
        for r in std_residues(src[cid]): ch.add(r.copy())
        model.add(ch)
    return st

def sasa_analysis(pdb, antigen_chains, partner_chains, n_points=200):
    sr=ShrakeRupley(n_points=n_points)
    complex_model=protein_only_model(pdb,antigen_chains+partner_chains)
    sr.compute(complex_model,level='R')
    complex_sasa={}
    for ch in complex_model[0]:
        for r in ch: complex_sasa[(ch.id,r.id)]=float(r.sasa)
    rows=[]; totals={}
    for group,chains in [('antigen',antigen_chains),('partner',partner_chains)]:
        iso=protein_only_model(pdb,chains); sr.compute(iso,level='R')
        total=0
        for ch in iso[0]:
            for r in ch:
                delta=float(r.sasa)-complex_sasa[(ch.id,r.id)]
                if delta>1e-8:
                    total+=delta
                    rows.append(dict(pdb=pdb,group=group,chain=ch.id,res=short(r),seq=r.id[1],delta_sasa=delta))
        totals[group]=total
    return pd.DataFrame(rows),totals

def cdr_maps():
    j=json.load(open(f'{ROOT}/sabdab_pdb_00004ogy_frontend_pdb.json'))
    out={}
    a=j['antibody_instances'][0]
    for key,chain_type in [('heavy_like_segment','H'),('light_like_segment','L')]:
        s=a[key]; seq=s['sequence']; mapping=[]; idx=0
        for item in s['numbering']:
            pos,aa=item
            if aa!='-':
                idx+=1; mapping.append((idx,pos,aa))
        cdr={}
        for c in ['cdr1','cdr2','cdr3']:
            st=seq.find(s[c])
            for i,pos,aa in mapping:
                if st<i<=st+len(s[c]): cdr[i]=(c,pos)
        out[chain_type]=(seq,mapping,cdr)
    return out

def main():
    os.makedirs(f'{ROOT}/tables',exist_ok=True)
    jobs=[
      ('4OGY',['A'],['H','L'],'4OGY_AHL'),('4OGY',['B'],['M','N'],'4OGY_BMN'),('4OGX',['A'],['H','L'],'4OGX_AHL'),
      ('7QOX',['A'],['C'],'7QOX_AC'),('7QOX',['B'],['D'],'7QOX_BD'),('7QOT',['A'],['C'],'7QOT_AC'),('7QOT',['B'],['D'],'7QOT_BD')]
    all_contacts=[]; all_polar=[]; all_salts=[]; all_sasa=[]; summaries=[]
    for pdb,ag,pt,name in jobs:
        c,p,s,_=contact_analysis(pdb,ag,pt)
        sa,tot=sasa_analysis(pdb,ag,pt)
        c['complex']=name;p['complex']=name;s['complex']=name;sa['complex']=name
        all_contacts.append(c);all_polar.append(p);all_salts.append(s);all_sasa.append(sa)
        summaries.append(dict(complex=name,pdb=pdb,antigen='+'.join(ag),partner='+'.join(pt),resolution={'4OGY':2.1,'4OGX':2.4,'7QOX':2.32,'7QOT':3.24}[pdb],
                              antigen_contact_residues=c.antigen_res.nunique(),partner_contact_residues=c.partner_res.nunique(),residue_pairs=len(c),
                              atom_pairs_4p5=len(_),candidate_NO_contacts_3p5=len(p),candidate_salt_bridges_4p0=len(s),
                              delta_sasa_antigen=tot['antigen'],delta_sasa_partner=tot['partner'],delta_sasa_total=tot['antigen']+tot['partner']))
    contacts=pd.concat(all_contacts,ignore_index=True); polar=pd.concat(all_polar,ignore_index=True); salts=pd.concat(all_salts,ignore_index=True); sasa=pd.concat(all_sasa,ignore_index=True)
    contacts.to_csv(f'{ROOT}/tables/interface_contacts.tsv',sep='\t',index=False)
    polar.to_csv(f'{ROOT}/tables/interface_candidate_polar.tsv',sep='\t',index=False)
    salts.to_csv(f'{ROOT}/tables/interface_candidate_salt.tsv',sep='\t',index=False)
    sasa.to_csv(f'{ROOT}/tables/interface_delta_sasa.tsv',sep='\t',index=False)
    pd.DataFrame(summaries).to_csv(f'{ROOT}/tables/interface_summary.tsv',sep='\t',index=False)
    print(pd.DataFrame(summaries).to_string(index=False))
    # consensus antibody interface
    ab=contacts[contacts.complex.str.startswith('4OG')]
    ag_sets=[set(zip(g.antigen_res,g.antigen_seq)) for _,g in ab.groupby('complex')]
    pt_sets=[set(zip(g.partner_chain.str.replace('M','H').str.replace('N','L'),g.partner_res,g.partner_seq)) for _,g in ab.groupby('complex')]
    ag_cons=set.intersection(*ag_sets);ag_union=set.union(*ag_sets)
    pt_cons=set.intersection(*pt_sets);pt_union=set.union(*pt_sets)
    print('\nAntibody antigen consensus',len(ag_cons),sorted(ag_cons,key=lambda x:x[1]))
    print('Antibody antigen union',len(ag_union),sorted(ag_union,key=lambda x:x[1]))
    print('Antibody partner consensus',len(pt_cons),sorted(pt_cons,key=lambda x:(x[0],x[2])))
    print('Antibody partner union',len(pt_union),sorted(pt_union,key=lambda x:(x[0],x[2])))
    for mut in [396,453,494,503]: print('engineered mutation',mut,'in union',any(x[1]==mut for x in ag_union),'in consensus',any(x[1]==mut for x in ag_cons))
    # CDR annotation of antibody contact residues
    maps=cdr_maps(); rows=[]
    for chain_type,(seq,mapping,cdr) in maps.items():
        for i,pos,aa in mapping:
            rows.append(dict(chain_type=chain_type,pdb_seq=i,imgt_pos=''.join(map(str,pos)),aa=aa,cdr=cdr.get(i,('',None))[0]))
    cmap=pd.DataFrame(rows); cmap.to_csv(f'{ROOT}/tables/antibody_cdr_map.tsv',sep='\t',index=False)
    ab2=ab.copy(); ab2['chain_type']=ab2.partner_chain.map(lambda x:'H' if x in 'HM' else 'L')
    m=ab2.merge(cmap,left_on=['chain_type','partner_seq'],right_on=['chain_type','pdb_seq'],how='left')
    m.to_csv(f'{ROOT}/tables/antibody_contacts_cdr_annotated.tsv',sep='\t',index=False)
    print('\nAntibody contact residues by CDR (union)')
    u=m.drop_duplicates(['complex','chain_type','partner_seq'])
    print(u.groupby(['chain_type','cdr']).size().to_string())
    print('\nConsensus paratope annotated')
    cons=[]
    for chain_type,res,seq in pt_cons:
        x=cmap[(cmap.chain_type==chain_type)&(cmap.pdb_seq==seq)].iloc[0]
        cons.append((chain_type,res,x.imgt_pos,x.cdr))
    print(cons)
    # antigen active-site burial in antibody complexes
    act=[]
    for pdb,ag,pt,name in jobs[:3]:
        sa=sasa[(sasa.complex==name)&(sasa.group=='antigen')]
        for pos in [434,483,578]:
            x=sa[sa.seq==pos]
            act.append(dict(complex=name,active_site_seq=pos,delta_sasa=float(x.delta_sasa.sum()) if len(x) else 0.0))
    pd.DataFrame(act).to_csv(f'{ROOT}/tables/antibody_active_site_sasa.tsv',sep='\t',index=False)
    print('\nActive-site residue burial')
    print(pd.DataFrame(act).to_string(index=False))
    # minimum antibody distance to catalytic residues
    rows=[]
    for pdb,ag,pt,name in jobs[:3]:
        s=parser.get_structure(pdb,f'{ROOT}/{pdb}.pdb')[0]
        for pos in [434,483,578]:
            ar=[r for c in ag for r in std_residues(s[c]) if r.id[1]==pos][0]
            aa=[a for r in std_residues(ar.get_parent()) for a in heavy_atoms(r)]
            # explicit list
            ar_atoms=[a for c in ag for r in std_residues(s[c]) if r.id[1]==pos for a in heavy_atoms(r)]
            pp=[a for c in pt for r in std_residues(s[c]) for a in heavy_atoms(r)]
            dmin=min(float(np.linalg.norm(a.coord-b.coord)) for a in ar_atoms for b in pp)
            closest=min(((float(np.linalg.norm(a.coord-b.coord)),b) for a in ar_atoms for b in pp),key=lambda z:z[0])[1]
            rows.append(dict(complex=name,active_site_seq=pos,active_site_res=short(ar),min_distance_to_antibody=dmin,closest_antibody_atom=f"{closest.get_parent().get_parent().id}:{short(closest.get_parent())}:{closest.get_name()}"))
    pd.DataFrame(rows).to_csv(f'{ROOT}/tables/antibody_active_site_distances.tsv',sep='\t',index=False)
    print('\nDistance to active-site residues')
    print(pd.DataFrame(rows).to_string(index=False))
    # cascade consensus
    for prefix in ['7QOX','7QOT']:
        x=contacts[contacts.complex.str.startswith(prefix)]
        sets=[set(zip(g.antigen_res,g.antigen_seq)) for _,g in x.groupby('complex')]
        psets=[set(zip(g.partner_res,g.partner_seq)) for _,g in x.groupby('complex')]
        print(f'\n{prefix} antigen consensus',len(set.intersection(*sets)),sorted(set.intersection(*sets),key=lambda z:z[1]))
        print(f'{prefix} partner consensus',len(set.intersection(*psets)),sorted(set.intersection(*psets),key=lambda z:z[1]))

if __name__=='__main__': main()
