from Bio.Align import PairwiseAligner
from Bio.Data.PDBData import protein_letters_3to1
from Bio.PDB import MMCIFParser
from Bio.PDB.Polypeptide import is_aa
from Bio.SVDSuperimposer import SVDSuperimposer
import json
import numpy as np

def residues(chain):
    return [r for r in chain if is_aa(r, standard=True)]
def residue_sequence(chain):
    return ''.join(protein_letters_3to1.get(r.get_resname(),'X') for r in residues(chain))
def heavy_atoms(chain):
    return [(r,a,np.array(a.coord,float)) for r in residues(chain) for a in r if a.element != 'H']
def contact_pairs(c1,c2,cutoff=4.0):
    a1=heavy_atoms(c1); a2=heavy_atoms(c2)
    c=np.array([x[2] for x in a1]); d=np.array([x[2] for x in a2]); pairs=[]
    for i in range(0,len(a1),250):
        dist=np.sqrt(((c[i:i+250,None,:]-d[None,:,:])**2).sum(2))
        ii,jj=np.where(dist<=cutoff)
        for x,y in zip(ii,jj):
            r1,atom1,_=a1[i+x]; r2,atom2,_=a2[y]
            pairs.append((r1,atom1,r2,atom2,float(dist[x,y])))
    return pairs
def contact_summary(c1,c2,cutoff=4.0):
    pairs=contact_pairs(c1,c2,cutoff); summary={}
    for r1,atom1,r2,atom2,dist in pairs:
        key=(r2.id[1],r2.get_resname()); old=summary.get(key)
        if old is None or dist<old['min_dist']:
            summary[key]={'resseq':r2.id[1],'resname':r2.get_resname(),'min_dist':dist,
                'partner_residue':r1.id[1],'partner_resname':r1.get_resname(),
                'partner_atom':atom1.name,'receptor_atom':atom2.name}
    return {'atom_pair_count':len(pairs),'unique_residue_count':len(summary),
            'min_distance':min((x[4] for x in pairs),default=None),
            'residues':[summary[k] for k in sorted(summary)]}
def sequence_map(chain_a,chain_b):
    ra,rb=residues(chain_a),residues(chain_b); sa,sb=residue_sequence(chain_a),residue_sequence(chain_b)
    aligner=PairwiseAligner(); aligner.mode='global'; aligner.match_score=2; aligner.mismatch_score=-2
    aligner.open_gap_score=-5; aligner.extend_gap_score=-1
    alignment=aligner.align(sa,sb)[0]; pairs=[]
    for (a0,a1),(b0,b1) in zip(*alignment.aligned):
        # PairwiseAligner aligned blocks are ungapped and of equal length.
        for ia,ib in zip(range(a0,a1),range(b0,b1)):
            if sa[ia]==sb[ib]: pairs.append((ra[ia],rb[ib]))
    return pairs

def kabsch(moving,fixed):
    svd=SVDSuperimposer(); svd.set(fixed,moving); svd.run(); rotation,translation=svd.get_rotran()
    return svd.get_rms(),rotation,translation

def main():
    parser=MMCIFParser(QUIET=True)
    s6=parser.get_structure('6UMG','/app/analysis/structures/6UMG.cif')[0]
    se=parser.get_structure('6E3Y','/app/analysis/structures/6E3Y.cif')[0]
    results={'6UMG':{},'6E3Y':{}}
    # Full sequences identify 6UMG C and 6E3Y R as CLR; 6UMG R and 6E3Y E are RAMP1.
    for antibody_chain in ['H','L']:
        for receptor_chain in ['C','R']:
            results['6UMG'][f'{antibody_chain}-{receptor_chain}']=contact_summary(
                s6[antibody_chain],s6[receptor_chain],4.0)
    for receptor_chain in ['E','R']:
        results['6E3Y'][f'P-{receptor_chain}']=contact_summary(se['P'],se[receptor_chain],4.0)
    maps={'CLR':sequence_map(s6['C'],se['R']),'RAMP1':sequence_map(s6['R'],se['E'])}
    inverse={name:{a.id[1]:b.id[1] for a,b in pairs} for name,pairs in maps.items()}
    shared={}
    for name,fab_chain,cgrp_chain in [('CLR','C','R'),('RAMP1','R','E')]:
        fab_contacts=set()
        for antibody_chain in ['H','L']:
            for _,_,receptor_residue,_,_ in contact_pairs(s6[antibody_chain],s6[fab_chain],4.0):
                fab_contacts.add(receptor_residue.id[1])
        cgrp_contacts={receptor_residue.id[1] for _,_,receptor_residue,_,_ in contact_pairs(se['P'],se[cgrp_chain],4.0)}
        overlap=[]
        for fab_number in sorted(fab_contacts):
            target_number=inverse[name].get(fab_number)
            if target_number in cgrp_contacts:
                overlap.append({'6UMG_resseq':fab_number,'6E3Y_resseq':target_number,
                                'resname':se[cgrp_chain][target_number].get_resname()})
        shared[name]={'fab_contact_residues':sorted(fab_contacts),
                      'cgrp_contact_residues':sorted(cgrp_contacts),
                      'aligned_shared_contacts':overlap}
    results['shared_contact_residues']=shared
    # Align receptor backbones by sequence-identical C-alpha atoms.
    pairs=[(ra,rb) for ra,rb in maps['CLR']+maps['RAMP1'] if 'CA' in ra and 'CA' in rb]
    moving=np.array([ra['CA'].coord for ra,rb in pairs]); fixed=np.array([rb['CA'].coord for ra,rb in pairs])
    rmsd,rotation,translation=kabsch(moving,fixed)
    fab_xyz=np.array([xyz for chain in ['H','L'] for _,_,xyz in heavy_atoms(s6[chain])])
    cgrp_xyz=np.array([xyz for _,_,xyz in heavy_atoms(se['P'])])
    transformed_fab=fab_xyz@rotation+translation
    mins=[]; clashes=0
    for i in range(0,len(transformed_fab),300):
        dist=np.sqrt(((transformed_fab[i:i+300,None,:]-cgrp_xyz[None,:,:])**2).sum(2))
        mins.append(float(dist.min())); clashes+=int((dist<3.0).sum())
    results['alignment']={'n_identical_aligned_ca':len(pairs),'ca_rmsd_A':float(rmsd)}
    results['superposed_fab_cgrp']={'min_heavy_atom_distance_A':min(mins),
        'atom_pair_count_below_3A':clashes,'fab_heavy_atoms':len(fab_xyz),'cgrp_heavy_atoms':len(cgrp_xyz)}
    with open('/app/analysis/structural_contacts.json','w') as handle: json.dump(results,handle,indent=2)
    for structure in ['6UMG','6E3Y']:
        print(structure)
        for key,value in results[structure].items():
            minimum=value['min_distance']
            print(key,'unique_contacts',value['unique_residue_count'],'min_A',round(minimum,2) if minimum is not None else None)
    for name,value in shared.items():
        print(name,'fab_contacts',len(value['fab_contact_residues']),'cgrp_contacts',
              len(value['cgrp_contact_residues']),'aligned_shared',value['aligned_shared_contacts'])
    print('alignment',results['alignment']); print('superposed_fab_cgrp',results['superposed_fab_cgrp'])
if __name__=='__main__': main()
