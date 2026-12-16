#!/usr/bin/env python3
import json, numpy as np, pandas as pd
from Bio.PDB import PDBParser, Superimposer
from Bio.Align import PairwiseAligner
from Bio.SeqUtils import seq1
from scipy.spatial import cKDTree
ROOT='/app/analysis'; parser=PDBParser(QUIET=True)
uniprot=json.load(open(f'{ROOT}/uniprot_P03952.json'))['sequence']['value']

def residues(chain): return [r for r in chain if r.id[0]==' ']
def atoms(chain): return [a for r in residues(chain) for a in r.get_atoms() if (a.element or a.get_name()[0]).upper()!='H']

def map_to_uniprot(chain, start=391, end=629):
    rs=residues(chain); seq=''.join(seq1(r.resname) for r in rs); target=uniprot[start-1:end]
    al=PairwiseAligner(); al.mode='global'; al.match_score=3; al.mismatch_score=-1; al.open_gap_score=-8; al.extend_gap_score=-1
    a=al.align(target,seq)[0]
    mp={}
    for (ts,te),(qs,qe) in zip(*a.aligned):
        for k in range(te-ts): mp[rs[qs+k].id]=start+ts+k
    return mp,a.score,len(seq),a

def superpose(ref_chain, moving_chain, ref_map, moving_map):
    ref=[];mov=[];keys=[]
    for r in residues(ref_chain):
        up=ref_map.get(r.id)
        if up is None or 'CA' not in r: continue
        matches=[x for x in residues(moving_chain) if moving_map.get(x.id)==up and 'CA' in x]
        if matches:
            ref.append(r['CA']);mov.append(matches[0]['CA']);keys.append(up)
    sup=Superimposer(); sup.set_atoms(ref,mov); sup.apply(moving_chain.get_parent().get_parent())
    return float(sup.rms),len(keys),keys

def main():
    complexes=[('4OGY','A',['H','L']),('4OGY','B',['M','N']),('4OGX','A',['H','L'])]
    peptides=[('5F8T','A','P'),('5F8X','A','B'),('5F8Z','A','B')]
    rows=[]; resrows=[]
    for c_pdb,c_ag,c_ab in complexes:
        cs=parser.get_structure(c_pdb,f'{ROOT}/{c_pdb}.pdb')[0]
        ref_chain=cs[c_ag]; ref_map={r.id:r.id[1] for r in residues(ref_chain)}
        ab_atoms=[(ch,a) for ch in c_ab for a in atoms(cs[ch])]
        ab_xyz=np.array([a.coord for _,a in ab_atoms])
        for p_pdb,p_ag,p_chain in peptides:
            ps=parser.get_structure(p_pdb,f'{ROOT}/{p_pdb}.pdb')[0]
            mp,score,nseq,aln=map_to_uniprot(ps[p_ag])
            rms,n,keys=superpose(ref_chain,ps[p_ag],ref_map,mp)
            # moving model now in reference frame; copy coordinates by reparse + transform is safer than sharing model objects
            ps2=parser.get_structure(p_pdb+'_x',f'{ROOT}/{p_pdb}.pdb')[0]
            # recompute map and transform
            mp2,_,_,_=map_to_uniprot(ps2[p_ag]); sup=Superimposer(); ref=[];mov=[]
            for r in residues(ref_chain):
                up=ref_map.get(r.id)
                if up is None or 'CA' not in r: continue
                ms=[x for x in residues(ps2[p_ag]) if mp2.get(x.id)==up and 'CA' in x]
                if ms: ref.append(r['CA']);mov.append(ms[0]['CA'])
            sup.set_atoms(ref,mov); sup.apply(ps2)
            pep_atoms=[(r,a) for r in residues(ps2[p_chain]) for a in r.get_atoms() if (a.element or a.get_name()[0]).upper()!='H']
            pep_xyz=np.array([a.coord for _,a in pep_atoms])
            d=cdist(pep_xyz,ab_xyz)
            rows.append(dict(complex=f'{c_pdb}_{c_ag}_{"".join(c_ab)}',peptide_structure=p_pdb,peptide_chain=p_chain,antigen_ca_rmsd=rms,aligned_ca=n,
                             min_distance=float(d.min()),atom_pairs_lt_2A=int((d<2.0).sum()),atom_pairs_lt_3A=int((d<3.0).sum()),atom_pairs_lt_4p5A=int((d<4.5).sum()),
                             peptide_atoms=len(pep_atoms),peptide_atoms_within_4p5=int((d.min(axis=1)<4.5).sum()),peptide_residues_within_4p5=len(set(r.id for r,a in pep_atoms if d[[i for i,(rr,aa) in enumerate(pep_atoms) if rr.id==r.id][0]].min()<4.5))))
            for r in residues(ps2[p_chain]):
                ra=[a for a in r.get_atoms() if (a.element or a.get_name()[0]).upper()!='H']; x=np.array([a.coord for a in ra])
                dd=cdist(x,ab_xyz); j=np.unravel_index(dd.argmin(),dd.shape)
                resrows.append(dict(complex=f'{c_pdb}_{c_ag}_{"".join(c_ab)}',peptide_structure=p_pdb,peptide_res=f'{seq1(r.resname)}{r.id[1]}',min_distance=float(dd.min()),closest_antibody_atom=f'{ab_atoms[j[1]][0]}:{seq1(ab_atoms[j[1]][1].get_parent().resname)}{ab_atoms[j[1]][1].get_parent().id[1]}:{ab_atoms[j[1]][1].get_name()}'))
    pd.DataFrame(rows).to_csv(f'{ROOT}/tables/peptide_inhibitor_overlap.tsv',sep='\t',index=False)
    pd.DataFrame(resrows).to_csv(f'{ROOT}/tables/peptide_inhibitor_residue_distances.tsv',sep='\t',index=False)
    print(pd.DataFrame(rows).to_string(index=False))
    print('\nPeptide residue distances')
    print(pd.DataFrame(resrows).to_string(index=False))

def cdist(a,b): return np.sqrt(((a[:,None,:]-b[None,:,:])**2).sum(axis=2))
if __name__=='__main__': main()
