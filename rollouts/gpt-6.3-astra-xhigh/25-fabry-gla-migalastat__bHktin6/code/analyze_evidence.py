from pathlib import Path
import json,re,csv,collections
import numpy as np
from scipy.spatial.distance import cdist
from Bio.PDB import MMCIFParser, Superimposer
from Bio.Data.PDBData import protein_letters_3to1
from Bio.SeqUtils import seq1
from Bio import SeqIO

ROOT=Path('/app/analysis/raw'); OUT=Path('/app/analysis/results'); OUT.mkdir(exist_ok=True)
# Parse clinical variation summaries and retain records explicitly assigned to GLA.
clin=json.loads((ROOT/'clinvar_GLA_esummary.json').read_text())['records']
explicit=[]
for uid,x in clin.items():
    names=' '.join(str(v.get('variation_name','')) for v in x.get('variation_set',[]))
    title=x.get('title','')
    if '(GLA)' not in names and '(GLA)' not in title:
        continue
    gc=x.get('germline_classification') or {}
    desc=gc.get('description','')
    traits=[t.get('trait_name','') for t in gc.get('trait_set',[])]
    variant_name=names or title
    # Canonical HGVS is NM_000169.3; capture a protein position and substitution if supplied.
    p=re.search(r'p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|Ter|\*|=)(?=[),; ]|$)',variant_name)
    posmatch=re.search(r'p\.([A-Z][a-z]{2})(\d+)',variant_name)
    pos=int(posmatch.group(2)) if posmatch else None
    variant_label=(p.group(0) if p else (re.search(r'p\.[^,;) ]+',variant_name).group(0) if re.search(r'p\.[^,;) ]+',variant_name) else ''))
    one=protein_letters_3to1.get(p.group(1).upper(),'X') if p else ''
    alt=protein_letters_3to1.get(p.group(3).upper(),'X') if p and p.group(3) not in ('Ter','*','=') else ('*' if p and p.group(3) in ('Ter','*') else ('=' if p else ''))
    is_missense=bool(p and p.group(1)!='Ter' and p.group(3) not in ('Ter','*','=') and desc in ('Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'))
    explicit.append({
       'uid':uid,'accession':x.get('accession'),'classification':desc,'review_status':gc.get('review_status',''),
       'traits':'|'.join(traits),'trait_fabry':('Fabry disease' in traits),
       'record_type':x.get('obj_type',''),'title':title,'variation_name':variant_name,
       'protein_change':variant_label,'position':pos,'ref_aa':one,'alt_aa':alt,
       'pathogenic_for_fabry':('Fabry disease' in traits and desc in ('Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic')),
       'pathogenic_missense_for_fabry':('Fabry disease' in traits and desc in ('Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic') and bool(p) and p.group(1)!='Ter' and p.group(3) not in ('Ter','*','=')),
       'gnomad':next((a.get('value','') for v in x.get('variation_set',[]) for a in v.get('allele_freq_set',[]) if 'gnomAD' in a.get('source','')),''),
    })
with open(OUT/'clinvar_gla_variants.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=explicit[0].keys());w.writeheader();w.writerows(explicit)
# Structural contact and alignment analysis.
parser=MMCIFParser(QUIET=True)
stru={n:parser.get_structure(n,str(ROOT/f'{n}.cif')) for n in ['3S5Y','3GXN','3HG2']}
def protein_residues(chain): return [r for r in chain if r.id[0]==' ']
def heavy_atoms(residues): return [a for r in residues for a in r if a.element not in ('H','D')]
bound=stru['3S5Y'][0]['A']; ligand=next(r for r in bound if r.resname=='DGJ')
lig_atoms=heavy_atoms([ligand]); lig_xyz=np.array([a.coord for a in lig_atoms])
prot=protein_residues(bound); prot_atoms=heavy_atoms(prot)
dmat=cdist(np.array([a.coord for a in prot_atoms]),lig_xyz)
# Atom-level minimum distance and nearby residues.
resmin={}
for i,a in enumerate(prot_atoms):
    r=a.get_parent(); key=(r.id[1],r.resname)
    d=float(dmat[i].min()); resmin[key]=min(d,resmin.get(key,1e9))
contacts=sorted([(pos,name,d) for (pos,name),d in resmin.items() if d<=6.0],key=lambda z:z[2])
with open(OUT/'dgJ_pocket_contacts_chainA.csv','w',newline='') as f:
    w=csv.writer(f);w.writerow(['auth_residue','resname','min_heavy_atom_distance_A','within_4A'])
    for pos,name,d in contacts:w.writerow([pos,name,f'{d:.3f}',d<=4.0])
# Geometric N/O pair candidates (proton donor/acceptor status not resolved by this distance screen).
hb=[]
for la in lig_atoms:
    if la.element not in ('N','O'): continue
    for pa in prot_atoms:
        if pa.element not in ('N','O'):continue
        d=float(np.linalg.norm(la.coord-pa.coord))
        if d<=3.6:
            r=pa.get_parent(); hb.append((la.name,la.element,r.id[1],r.resname,pa.name,pa.element,d))
with open(OUT/'dgJ_N_O_close_pairs.csv','w',newline='') as f:
    w=csv.writer(f);w.writerow(['ligand_atom','ligand_element','residue','resname','protein_atom','protein_element','distance_A'])
    for row in sorted(hb,key=lambda z:z[-1]):w.writerow([*row[:-1],f'{row[-1]:.3f}'])
# Verify auth numbering versus canonical sequence.
seqrec=SeqIO.read(ROOT/'uniprot_P06280.fasta','fasta'); canonical=str(seqrec.seq)
assert len(canonical)==429
resmap={r.id[1]:r for r in protein_residues(bound)}
seq_matches=[]
for pos,r in resmap.items():
    if 1<=pos<=len(canonical):seq_matches.append(canonical[pos-1]==protein_letters_3to1.get(r.resname,'X'))
assert all(seq_matches), 'PDB residue numbering does not match UniProt precursor coordinates'
# Bound-to-unbound superposition via matching C-alpha atoms, then calculate pocket/local movement.
contact_positions={pos for pos,name,d in contacts if d<=5.0}
def align_and_measure(ref_name):
    ref=stru[ref_name][0]['A']; fixed=[];moving=[];positions=[]
    for pos,rb in resmap.items():
        if pos not in ref:continue
        rr=ref[pos]
        if 'CA' in rb and 'CA' in rr:
            fixed.append(rb['CA']);moving.append(rr['CA']);positions.append(pos)
    sup=Superimposer();sup.set_atoms(fixed,moving)
    # apply transformed moving coordinates to a cloned structure to preserve source.
    sup.apply(list(ref.get_atoms()))
    disps={pos:float(np.linalg.norm(resmap[pos]['CA'].coord-ref[pos]['CA'].coord)) for pos in positions}
    local=[disps[p] for p in positions if p in contact_positions]
    # C-alpha RMSD for active-site contact residues (after global fit).
    local_rms=float(np.sqrt(np.mean(np.square(local)))) if local else float('nan')
    return {'reference':ref_name,'matched_CA':len(positions),'global_CA_RMSD_A':float(sup.rms),
            'pocket_contact_CA_count':len(local),'pocket_contact_CA_RMSD_A':local_rms,
            'pocket_contact_CA_mean_shift_A':float(np.mean(local)) if local else None,
            'pocket_contact_CA_max_shift_A':float(max(local)) if local else None,
            'largest_shifts':sorted([(p,d,resmap[p].resname) for p,d in disps.items()],key=lambda z:z[1],reverse=True)[:15],
            'residue_shifts':disps}
comparisons=[align_and_measure(n) for n in ['3GXN','3HG2']]
# Pathogenic/benign distribution on coordinates and distance of variant C-alpha to bound DGJ.
allvar=[]
for v in explicit:
    if not v['position']: continue
    pos=v['position']; dca=''
    if pos in resmap and 'CA' in resmap[pos]: dca=float(cdist([resmap[pos]['CA'].coord],lig_xyz).min())
    v['structure_residue_present']=pos in resmap
    v['distance_CA_to_DGJ_A']=dca
    v['within_5A_of_DGJ_CA']=bool(dca!='' and dca<=5)
    allvar.append(v)
with open(OUT/'clinvar_gla_variants_mapped.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=allvar[0].keys());w.writeheader();w.writerows(allvar)
# Summary tables.
classes=collections.Counter(v['classification'] for v in explicit)
missense_path=[v for v in explicit if v['pathogenic_missense_for_fabry']]
unique_missense=sorted({v['protein_change'] for v in missense_path})
path_variants=[v for v in explicit if v['pathogenic_for_fabry']]
review=collections.Counter(v['review_status'] for v in path_variants)
benign=[v for v in explicit if v['trait_fabry'] and v['classification'] in ('Benign','Likely benign','Benign/Likely benign')]
coords={v['position'] for v in missense_path if v['position'] in resmap}
contacts_for_vars=sorted({v['protein_change'] for v in missense_path if v.get('within_5A_of_DGJ_CA')})
pocket_positions={pos for pos,name,d in contacts if d<=5.0}
pocket_variant_changes={v['protein_change'] for v in missense_path if v['position'] in pocket_positions}
pocket_variant_positions={v['position'] for v in missense_path if v['position'] in pocket_positions}
summary={
 'explicit_gla_records':len(explicit),'record_type_counts':dict(collections.Counter(v['record_type'] for v in explicit)),
 'classification_counts':dict(classes),'fabry_pathogenic_records':len(path_variants),
 'fabry_pathogenic_record_review_status_counts':dict(review),
 'fabry_pathogenic_records_with_protein_position':sum(v['position'] is not None for v in path_variants),
 'fabry_pathogenic_missense_records':len(missense_path),'fabry_pathogenic_unique_missense_changes':len(unique_missense),
 'fabry_pathogenic_unique_missense_positions':len({v['position'] for v in missense_path if v['position']}),
 'fabry_pathogenic_missense_positions_present_in_3S5Y':len(coords),
 'fabry_pathogenic_missense_unique_changes_with_CA_within_5A_DGJ':len(contacts_for_vars),
 'fabry_pathogenic_missense_unique_changes_at_residues_with_heavy_atom_within_5A_DGJ':len(pocket_variant_changes),
 'fabry_pathogenic_missense_positions_at_residues_with_heavy_atom_within_5A_DGJ':len(pocket_variant_positions),
 'fabry_benign_or_likely_benign_records':len(benign),
 'sample_unique_missense_changes':unique_missense[:100],
 'structural':{'PDB_3S5Y_DGJ_chainA_ligand_atom_count':len(lig_atoms),'chainA_pocket_contacts_le_4A':sum(d<=4 for _,_,d in contacts),
    'chainA_pocket_contacts_le_5A':sum(d<=5 for _,_,d in contacts),'contacts':contacts,
    'N_O_pairs_le_3_6A':hb,'bound_to_unbound_comparisons':comparisons},
}
(OUT/'analysis_summary.json').write_text(json.dumps(summary,indent=2))
print(json.dumps({k:v for k,v in summary.items() if k not in ('sample_unique_missense_changes','structural')},indent=2))
print('\nDGJ protein contacts <=4 A:')
for p,n,d in contacts:
    if d<=4: print(f'{n}{p}: {d:.2f} A')
print('\nNearby N/O pairs <=3.6 A:')
for row in sorted(hb,key=lambda z:z[-1]):print(f'{row[0]}--{row[3]}{row[2]}:{row[4]} {row[-1]:.2f} A')
print('\nStructural comparison:')
for c in comparisons: print(c['reference'],f"global={c['global_CA_RMSD_A']:.3f} A, pocket={c['pocket_contact_CA_RMSD_A']:.3f} A, matched={c['matched_CA']}")
