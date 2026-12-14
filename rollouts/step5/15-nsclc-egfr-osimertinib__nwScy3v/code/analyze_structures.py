from pathlib import Path
import json, re, itertools
import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser
from Bio.SVDSuperimposer import SVDSuperimposer
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.Align import PairwiseAligner

ROOT=Path('/app/data/raw/rcsb')
OUT=Path('/app/analysis/tables'); OUT.mkdir(exist_ok=True)
ref=''.join(x.strip() for x in open('/app/data/raw/uniprot/P00533.fasta') if not x.startswith('>'))
parser=MMCIFParser(QUIET=True)
aligner=PairwiseAligner(); aligner.mode='global'; aligner.match_score=2; aligner.mismatch_score=-1; aligner.open_gap_score=-5; aligner.extend_gap_score=-0.5

def getseq(d):
    s=d['_entity_poly.pdbx_seq_one_letter_code_can'][0]
    return re.sub(r'\s','',s)

def seq_map(seq):
    aln=aligner.align(ref,seq)[0]
    mapping={}; differences=[]
    for (rs,re),(ss,se) in zip(aln.aligned[0],aln.aligned[1]):
        for r,s in zip(range(rs,re),range(ss,se)):
            mapping[s+1]=r+1
            if ref[r]!=seq[s]: differences.append({'uniprot_pos':r+1,'ref_aa':ref[r],'pdb_aa':seq[s],'entity_seq_pos':s+1})
    return mapping,differences

def residue_map(d,mapping):
    out={}
    keys=['pdb_strand_id','auth_seq_num','seq_id']
    for ch,auth,seqid in zip(*(d['_pdbx_poly_seq_scheme.'+k] for k in keys)):
        if not auth.isdigit() or not seqid.isdigit(): continue
        if int(seqid) in mapping: out[(ch,int(auth))]=mapping[int(seqid)]
    return out

def analyze(pdb):
    path=ROOT/f'{pdb}.cif'; d=MMCIF2Dict(str(path)); st=next(parser.get_structure(pdb,str(path)).get_models())
    seq=getseq(d); mapping,diffs=seq_map(seq)
    amap=residue_map(d,mapping)
    # Locate EGFR polymer chain and ligand component.
    poly_chains=[]
    for ch in st:
        if any(r.id[0]==' ' and r.resname in {'ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE','LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL'} for r in ch):
            poly_chains.append(ch)
    lig_res=[r for ch in st for r in ch if r.resname in {'YY3','Q6K'}]
    if not lig_res: return None
    lig=lig_res[0]; lig_ch=lig.parent
    protein_atoms=[]
    for ch in poly_chains:
        for r in ch:
            if r.id[0]!=' ': continue
            for a in r:
                if a.element not in {'H','D'}: protein_atoms.append((ch.id,r,a))
    lig_atoms=[a for a in lig if a.element not in {'H','D'}]
    pairs=[]
    for chain_id,r,a in protein_atoms:
        for b in lig_atoms:
            dist=float(np.linalg.norm(a.coord-b.coord))
            if dist<=4.0: pairs.append((dist,chain_id,r.resname,r.id[1],a.name,b.name))
    contacts={}
    for dist,chain_id,resname,seqid,atom,ligatom in pairs:
        key=(resname,amap.get((chain_id,int(seqid)),int(seqid)))
        contacts[key]=min(contacts.get(key,999),dist)
    cys=[r for ch in poly_chains for r in ch if r.resname=='CYS' and amap.get((ch.id,r.id[1]))==797]
    cys_dist=None; cys_lig_atom=None
    if cys:
        sg=[a for a in cys[0] if a.name=='SG']
        if sg:
            vals=[(float(np.linalg.norm(a.coord-sg[0].coord)),a.name) for a in lig_atoms]
            cys_dist,cys_lig_atom=min(vals)
    covalent=[]
    for i,t in enumerate(d.get('_struct_conn.conn_type_id',[])):
        if t=='covale':
            covalent.append({'ptnr1':d['_struct_conn.ptnr1_label_comp_id'][i]+':'+d['_struct_conn.ptnr1_auth_seq_id'][i],
                             'ptnr2':d['_struct_conn.ptnr2_label_comp_id'][i]+':'+d['_struct_conn.ptnr2_auth_seq_id'][i]})
    bf=np.array([float(a.bfactor) for a in lig_atoms])
    summary={'pdb_id':pdb,'title':d.get('_struct.title',[''])[0],
             'resolution':float(d.get('_refine.ls_d_res_high',[float('nan')])[0]),
             'ligand_component':lig.resname,'ligand_atoms_heavy':len(lig_atoms),
             'ligand_mean_bfactor':float(bf.mean()),'ligand_min_bfactor':float(bf.min()),
             'protein_contacts_4A':len(contacts),'cys797_SG_ligand_min_distance_A':cys_dist,
             'cys797_nearest_ligand_atom':cys_lig_atom,'covalent_records':covalent,
             'sequence_differences_vs_uniprot':diffs,
             'contact_residues':[{'resname':k[0],'uniprot_pos':k[1],'min_distance_A':round(v,3)} for k,v in sorted(contacts.items(),key=lambda x:x[1])]}
    return summary,st,poly_chains,lig,mapping

ids=['4ZAU','6JXT','6JWL','6JX0','6JX4','6LUD','7K1H','7LGS','9BY4','9BY6','9GDV']
results={}; structures={}
for pdb in ids:
    x=analyze(pdb)
    if x:
        results[pdb],structures[pdb]=x[0],x[1:]
        s=results[pdb]
        print(pdb,'res',s['resolution'],'contacts',s['protein_contacts_4A'],'C797-SG',s['cys797_SG_ligand_min_distance_A'],'cov',s['covalent_records'],'diffs',[(z['uniprot_pos'],z['ref_aa'],z['pdb_aa']) for z in s['sequence_differences_vs_uniprot']],flush=True)
json.dump(results,open(OUT/'structure_contacts.json','w'),indent=2)
pd.DataFrame([{k:v for k,v in s.items() if k not in {'covalent_records','sequence_differences_vs_uniprot','contact_residues'}}|{'sequence_differences_vs_uniprot':';'.join(f"{z['uniprot_pos']}{z['ref_aa']}>{z['pdb_aa']}" for z in s['sequence_differences_vs_uniprot'])} for s in results.values()]).to_csv(OUT/'structure_summary.csv',index=False)

# Superpose conserved kinase C-alpha atoms; report ligand pose and pocket differences.
def ligand_rmsd(a,b):
    sa,pa,la,ma=structures[a]; sb,pb,lb,mb=structures[b]
    # construct auth numbering is shared for these EGFR kinase-domain structures
    ca={}
    # Each mapping is entity-sequence position -> UniProt position; reconstruct
    # it from the corresponding mmCIF polymer scheme and auth residue numbers.
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict
    amaps=[]
    for pdb in [a,b]:
        d=MMCIF2Dict(str(ROOT/f'{pdb}.cif'))
        seq=getseq(d); mp,_=seq_map(seq)
        amaps.append(residue_map(d,mp))
    for tag,polys,rm in zip(['a','b'],[pa,pb],amaps):
        vals={}
        for ch in polys:
            for r in ch:
                if r.resname=='CYS' or r.id[0]!=' ': continue
                up=rm.get((ch.id,r.id[1]))
                if 'CA' in r and up is not None and 696<=up<=1022:
                    vals[up]=r['CA'].coord
        ca[tag]=vals
    common=sorted(set(ca['a'])&set(ca['b']))
    xyz_a=np.array([ca['a'][k] for k in common]); xyz_b=np.array([ca['b'][k] for k in common])
    sup=SVDSuperimposer(); sup.set(xyz_a,xyz_b); sup.run(); rot,tran=sup.get_rotran()
    aa={z.name:z.coord for z in la if z.element!='H'}; bb={z.name:(z.coord@rot+tran) for z in lb if z.element!='H'}
    names=sorted(set(aa)&set(bb)); lr=float(np.sqrt(np.mean([np.sum((aa[k]-bb[k])**2) for k in names])))
    pocket=[k for k in [718,719,723,745,769,770,771,773,788,790,792,793,796,797,800,801,802,806,812,815,817,820,833,835,836,837,840,841,842,845,848,851,853,854,855,858] if k in ca['a'] and k in ca['b']]
    pr=float(np.sqrt(np.mean([np.sum((ca['a'][k]-(ca['b'][k]@rot+tran))**2) for k in pocket])))
    return {'structure_a':a,'structure_b':b,'common_CA_atoms':len(common),'protein_CA_RMSD_A':float(sup.get_rms()),'ligand_common_atoms':len(names),'ligand_RMSD_A':lr,'pocket_CA_RMSD_A':pr,'pocket_residues':len(pocket)}
rows=[ligand_rmsd(a,b) for a,b in [('6JXT','6JWL'),('6JXT','4ZAU'),('6JWL','4ZAU'),('6JXT','6JX0'),('6JWL','6JX0'),('6JX0','6JX4'),('9BY4','9BY6')]]
pd.DataFrame(rows).to_csv(OUT/'structure_alignment.csv',index=False)
print(pd.DataFrame(rows).to_string(index=False))
