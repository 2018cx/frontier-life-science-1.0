from pathlib import Path
from collections import defaultdict
import json
import gzip
import xml.etree.ElementTree as ET
import numpy as np
from Bio import SeqIO, Align
from Bio.Align import substitution_matrices
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.spatial.distance import cdist

DIR=Path(__file__).resolve().parent

def cif(pdb):
    return MMCIF2Dict(str(DIR / f'{pdb}.cif'))

def metadata(d):
    for typ, columns in {
        '_entity_src_gen': ['entity_id','pdbx_gene_src_scientific_name','pdbx_gene_src_ncbi_taxonomy_id'],
        '_struct_ref_seq': ['pdbx_strand_id','pdbx_db_accession','db_align_beg','db_align_end'],
        '_struct_ref_seq_dif': ['pdbx_pdb_strand_id','pdbx_auth_seq_num','db_mon_id','mon_id','details'],
        '_pdbx_entity_nonpoly': ['comp_id','name']
    }.items():
        cols=[d.get(f'{typ}.{col}', []) for col in columns]
        for row in zip(*cols): print(typ, *row)
    for field in ['_exptl.method','_refine.ls_d_res_high','_refine.ls_R_factor_R_work','_refine.ls_R_factor_R_free']:
        print(field, d.get(field))

def atoms(d):
    cols=['group_PDB','type_symbol','label_atom_id','label_alt_id','label_comp_id','label_asym_id',
          'auth_asym_id','auth_seq_id','Cartn_x','Cartn_y','Cartn_z','occupancy','B_iso_or_equiv','pdbx_PDB_model_num']
    data = []
    for group,element,atom,alt,res,label,chain,num,x,y,z,occ,b,model in zip(*(d[f'_atom_site.{c}'] for c in cols)):
        if element in {'H','D'} or model != '1' or alt not in {'.','A'}: continue
        data.append((group,element,atom,res,label,chain,int(num),[float(x),float(y),float(z)],float(occ),float(b)))
    return data

def coords(at):
    return np.array([a[7] for a in at])

def contacts(at,lig,cutoff):
    dd=cdist(coords(at),coords(lig))
    grouped=defaultdict(list)
    for i,j in np.argwhere(dd <= cutoff):
        a,b=at[i],lig[j]
        grouped[(a[5],a[6],a[3])].append((dd[i,j],a[2],b[2]))
    return {k:(min(v),len(v)) for k,v in grouped.items()}

human=str(SeqIO.read(DIR/'EPAS1.fasta','fasta').seq)
mouse=str(SeqIO.read(DIR/'mouse_EPAS1.fasta','fasta').seq)
aligner=Align.PairwiseAligner(mode='global',substitution_matrix=substitution_matrices.load('BLOSUM62'), open_gap_score=-11, extend_gap_score=-1)
ali=aligner.align(mouse,human)[0]
mp={int(m)+1:int(h)+1 for m,h in zip(*ali.indices) if m>=0 and h>=0}
print('UniProt sequence lengths mouse/human:',len(mouse),len(human))
print('Full-length alignment:', len(mp),'paired positions,',sum(mouse[m-1]==human[h-1] for m,h in mp.items()),'identities,',ali.shape[1],'total columns')
d=cif('7W80')
print('\n7W80'); metadata(d)
seq=d['_entity_poly.pdbx_seq_one_letter_code_can'][1].replace('\n','')
assert seq[1:]==mouse[2:361]
print('7W80 chain B equals mouse 3–361 after initiating Met;',sum(mouse[m-1]==human[mp[m]-1] for m in range(3,362) if m in mp),'identities among',sum(m in mp for m in range(3,362)),'paired construct positions')
a=atoms(d)
lig=[v for v in a if v[3]=='72Q']; prot=[v for v in a if v[0]=='ATOM']; waters=[v for v in a if v[3]=='HOH']
print('Ligand instances', sorted({(v[4],v[5],v[6]) for v in lig}), 'heavy atoms',len(lig),'occupancy',sorted({v[8] for v in lig}),'mean atom B', np.mean([v[9] for v in lig]))
print('Ligand dictionary InChIKey',json.loads((DIR/'72Q.json').read_text())['rcsb_chem_comp_descriptor']['InChIKey'])
with gzip.open(DIR/'7w80_validation.xml.gz') as f:
    valid=ET.parse(f).find('.//ModelledSubgroup[@resname="72Q"]')
    print('wwPDB ligand-level map fit', {k:valid.get(k) for k in ['rscc','rsr','EDIAm','avgoccu']})
cont=contacts(prot,lig,5.0)
print('cutoff, EPAS1 residue count, distinct pair count, identities to human')
for c in [3.5,4.0,4.5,5.0]:
    rec=contacts(prot,lig,c)
    print(c,len(rec),sum(rec[k][1] for k in rec),sum(mouse[n-1]==human[mp[n]-1] for _,n,_ in rec), 'chain(s)',sorted({i[0] for i in rec}))
print('Mouse residue, human position and identity, closest atom pair, distance A, pairs <=5 A')
for (_,n,r), ((ds,p,q),ct) in sorted(cont.items()):
    h=mp[n]; print(f'{r}{n} {human[h-1]}{h} {p}:{q} {ds:.3f} {ct}')
for chain in ['A','B']:
    ca=[v for v in prot if v[5]==chain]; dm=cdist(coords(ca),coords(lig)); i,j=np.unravel_index(dm.argmin(),dm.shape)
    print('Min distance to 7W80 chain',chain,ca[i][2:7],lig[j][2],f'{dm[i,j]:.3f}')
print('Nearby water(s) <=3.5 A:',contacts(waters,lig,3.5) if waters else {})

mca={v[6]:v[7] for v in prot if v[5]=='B' and v[2]=='CA'}
for pdb,comp in [('5TBM','79A'),('5UFP','86D')]:
    print('\n',pdb); hr=cif(pdb); metadata(hr); ha=atoms(hr)
    hp=[v for v in ha if v[0]=='ATOM' and v[5]=='A']; hl=[v for v in ha if v[3]==comp]
    assert len({(v[4],v[5],v[6]) for v in hl})==1
    hca={v[6]:v[7] for v in hp if v[2]=='CA'}
    ix=[m for m,h in mp.items() if m in mca and h in hca and 239<=h<=348]
    x=np.array([mca[m] for m in ix]); y=np.array([hca[mp[m]] for m in ix]); xc=x.mean(0); yc=y.mean(0)
    u,s,vt=np.linalg.svd((x-xc).T @ (y-yc)); fix=np.diag([1,1,np.linalg.det(u@vt)]); R=u@fix@vt
    fit=lambda xx: (xx-xc)@R+yc
    rms=lambda xx,yy: np.sqrt(np.mean(np.sum((xx-yy)**2,axis=1)))
    selected=[n for _,n,_ in cont if mp[n] in hca]
    mouse_contacts={mp[n] for n in selected}
    print(f'Human {comp} heavy atoms: {len(hl)}; fit {len(ix)} CA RMSD={rms(fit(x),y):.3f} A; {len(selected)} pocket CA RMSD={rms(fit(np.array([mca[n] for n in selected])),np.array([hca[mp[n]] for n in selected])):.3f} A')
    for cutoff in [4,5]:
        hcon={n for _,n,_ in contacts(hp,hl,cutoff)}
        mcon={mp[n] for _,n,_ in contacts(prot,lig,cutoff)}
        print(f'Within {cutoff} A: mouse {len(mcon)} human {len(hcon)} shared {len(mcon & hcon)}; mouse-only {sorted(mcon-hcon)}; human-only {sorted(hcon-mcon)}')
    print(f'Centroid separation between transformed 72Q and observed {comp}: {np.linalg.norm(fit(coords(lig)).mean(0)-coords(hl).mean(0)):.3f} A')
    for res in [323]:
        n=next(n for n,h in mp.items() if h==res)
        vv=[v for v in prot if v[5]=='B' and v[6]==n]
        print(f'WT human {human[res-1]}{res} mapping to mouse {mouse[n-1]}{n}, nearest mouse residue–72Q distance {cdist(coords(vv),coords(lig)).min():.3f} A')
