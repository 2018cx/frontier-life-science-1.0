#!/usr/bin/env python3
"""Rebuild psoriasis/TYK2 genetic and ligand-structure evidence from public data.

The script reads tabix-indexed summary statistics, annotates variants, requests LD,
and performs a graph/coordinate analysis of deposited protein-ligand structures.
It intentionally does not query target/affinity aggregation databases.
"""
from pathlib import Path
import gzip, json, math, re, time
import requests
import pysam
import gemmi
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from Bio.Align import PairwiseAligner
from Bio.SeqUtils import seq1
import numpy as np

ROOT=Path('/app/analysis')
RAW=ROOT/'raw'; RESULTS=ROOT/'results'; PDB=RAW/'pdb'
for p in (RAW,RESULTS,PDB):p.mkdir(parents=True,exist_ok=True)
S=requests.Session(); S.headers.update({'User-Agent':'TYK2-evidence-rebuild/1.0 (public-data analysis)'})

def get(url, **kw):
    last=None
    for attempt in range(5):
        try:
            r=S.get(url,timeout=90,**kw); r.raise_for_status(); return r
        except requests.RequestException as e:
            last=e
            if attempt==4: raise
            time.sleep(2**attempt)
    raise last

def save(url,path):
    path=Path(path)
    if not path.exists() or path.stat().st_size==0:
        path.write_bytes(get(url).content)
    return path

# FinnGen R10 raw psoriasis GWAS statistics, indexed retrieval around TYK2 (GRCh38).
fin_url='https://storage.googleapis.com/finngen-public-data-r10/summary_stats/finngen_R10_L12_PSORIASIS.gz'
fin_path=RESULTS/'finngen_R10_L12_PSORIASIS_chr19_TYK2.tsv'
if not fin_path.exists():
    ft=pysam.TabixFile(fin_url)
    fin_header=ft.header[0]
    fin_lines=list(ft.fetch('19',10345000,10385000))
    fin_path.write_text(fin_header+'\n'+'\n'.join(fin_lines)+'\n')
else:
    fin_file=fin_path.read_text().splitlines()
    fin_header=fin_file[0]
    fin_lines=fin_file[1:]
fin_cols=fin_header.lstrip('#').split('\t')
fin_rows=[dict(zip(fin_cols,x.split('\t'))) for x in fin_lines]

# Independent, harmonised GWAS Catalog summary-statistics file (Catalog used only
# to locate this file; all association evidence below is computed from its rows).
gc_url='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90472001-GCST90473000/GCST90472771/harmonised/GCST90472771.h.tsv.gz'
gc_meta_url=gc_url+'-meta.yaml'
gc_meta_path=RESULTS/'GCST90472771_meta.yaml'
if not gc_meta_path.exists(): gc_meta_path.write_text(get(gc_meta_url).text)
gc_meta=gc_meta_path.read_text()
gc_path=RESULTS/'GCST90472771_chr19_TYK2.tsv'
if not gc_path.exists():
    gt=pysam.TabixFile(gc_url)
    gc_lines=list(gt.fetch('19',10345000,10385000))
    gc_path.write_text('\n'.join(gc_lines)+'\n')
else:
    gc_lines=gc_path.read_text().splitlines()
# Harmonised GWAS-SSF order from its deposited metadata: chromosome, position,
# effect allele, other allele, beta, SE, frequency, p, variant ID, direction, ...
gc_rows=[]
for line in gc_lines:
    f=line.split('\t')
    if len(f)>=9: gc_rows.append({'chrom':f[0],'pos':f[1],'effect_allele':f[2],
        'other_allele':f[3],'beta':f[4],'se':f[5],'eaf':f[6],'p':f[7],
        'rsid':f[8],'direction':f[9] if len(f)>9 else ''})

# Ensembl VEP consequence annotation of region-significant and coding candidates.
ids=['rs34536443','rs35251378','rs11085727','rs11085725','rs34725611',
     'rs2304256','rs12720356','rs2304257','rs280497']
vep_path=RESULTS/'vep_TYK2_variants.json'
if not vep_path.exists():
    v=S.post('https://rest.ensembl.org/vep/human/id',
      headers={'Content-Type':'application/json','Accept':'application/json'},json={'ids':ids},timeout=90)
    v.raise_for_status(); vep_path.write_text(v.text)
vep=json.loads(vep_path.read_text())

# Reference LD in 1000 Genomes GBR, used only as descriptive LD (not as FinnGen
# conditional analysis or fine-mapping LD).
pairs=[('rs34536443','rs35251378'),('rs34536443','rs12720356'),
       ('rs34536443','rs2304256'),('rs35251378','rs12720356'),
       ('rs12720356','rs2304256'),('rs35251378','rs2304256')]
ld_file=RESULTS/'ld_1000G_pairs.json'
if not ld_file.exists():
    ld={}
    for a,b in pairs:
        u=f'https://rest.ensembl.org/ld/human/pairwise/{a}/{b}/1000GENOMES:phase_3:EUR?content-type=application/json'
        try: ld[a+'|'+b]=get(u).json()
        except Exception as e: ld[a+'|'+b]={'error':str(e)}
    ld_file.write_text(json.dumps(ld,indent=2))

# Compound identity: PubChem provides the raw SDF only; RCSB provides the ligand
# dictionary and deposited coordinates. No bioactivity database was queried.
sdf_path=save('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/134821691/SDF',RAW/'deucravacitinib_pubchem.sdf')
for pid in ['6NZP','4L00','5UT4']:
    save(f'https://files.rcsb.org/download/{pid}.cif',PDB/f'{pid}.cif')
    ep=RESULTS/f'RCSB_{pid}_entry.json'
    if not ep.exists():
        entry=get(f'https://data.rcsb.org/rest/v1/core/entry/{pid}').json()
        ep.write_text(json.dumps(entry,indent=2))
chem_path=RESULTS/'RCSB_LB7_chemcomp.json'
if not chem_path.exists():
    chemcomp=get('https://data.rcsb.org/rest/v1/core/chemcomp/LB7').json()
    chem_path.write_text(json.dumps(chemcomp,indent=2))
chemcomp=json.loads(chem_path.read_text())

# Compare heavy-atom connectivity after removing the three deuterium labels.
drug=Chem.SDMolSupplier(str(sdf_path),removeHs=False)[0]
if drug is None: raise ValueError('Could not parse PubChem SDF')
drug0=Chem.Mol(drug)
for atom in drug0.GetAtoms():
    if atom.GetIsotope(): atom.SetIsotope(0)
drug_heavy=Chem.RemoveHs(drug0)
lig=Chem.MolFromSmiles(chemcomp['rcsb_chem_comp_descriptor']['SMILES'])
if lig is None: raise ValueError('Could not parse RCSB LB7 SMILES')
lig=Chem.RemoveHs(lig)
# Exact molecular graph isomorphism, not merely a scaffold/substructure match.
exact_graph=(drug_heavy.GetNumAtoms()==lig.GetNumAtoms() and
             drug_heavy.GetNumBonds()==lig.GetNumBonds() and
             drug_heavy.HasSubstructMatch(lig, useChirality=True) and
             lig.HasSubstructMatch(drug_heavy, useChirality=True))

# Extract TYK2 JH2 ligand contacts and align comparator JAK1/JAK2 JH2 structures.
std3={'ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE','LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL'}
def chain_seq(chain):
    rs=[r for r in chain if r.name in std3 and any(a.name=='CA' for a in r)]
    return rs,''.join(seq1(r.name,custom_map={'UNK':'X'}) for r in rs)

def heavy_atoms(chain, exclude_lig=False):
    out=[]
    for r in chain:
      if exclude_lig and r.name=='LB7': continue
      if r.name not in std3: continue
      for a in r:
        if a.element.name not in ('H','D'):
          out.append((r,a))
    return out

ref=gemmi.read_structure(str(PDB/'6NZP.cif'))[0]
refchain=ref['A']; ligand_res=next(r for r in refchain if r.name=='LB7')
lig_atoms=[a for a in ligand_res if a.element.name not in ('H','D')]
contacts={}
for r,a in heavy_atoms(refchain):
    if r.name=='LB7': continue
    ds=[a.pos.dist(la.pos) for la in lig_atoms]
    d=min(ds)
    if d<4.0:
       contacts[(r.name,r.seqid.num)]=d

entry_6nzp=json.loads((RESULTS/'RCSB_6NZP_entry.json').read_text())
resolutions=entry_6nzp.get('rcsb_entry_info',{}).get('resolution_combined',[])
struct_results={'pubchem_cid':134821691,'pubchem_sdf_formula':rdMolDescriptors.CalcMolFormula(drug),
                'pdb_ligand':'LB7','pdb_entry':'6NZP','pdb_resolution_A':None,
                'deuterium_atoms':sum(a.GetIsotope()>0 for a in drug.GetAtoms()),
                'pdb_formula':chemcomp['chem_comp']['formula'], 'heavy_atom_graph_isomorphic':bool(exact_graph),
                'TYK2_ligand_contacts_le_4A':[],'comparators':{}}
for (rn,pos),d in sorted(contacts.items(),key=lambda x:x[1]):
    struct_results['TYK2_ligand_contacts_le_4A'].append({'residue':rn,'position':pos,'min_heavy_atom_distance_A':round(d,3)})
# N/O intermolecular proximity list (distances are coordinate observations; no
# hydrogen-bond directionality/protonation is inferred from distances alone).
no_pairs=[]
for r in refchain:
    if r.name not in std3: continue
    for a in r:
        if a.element.name not in ('N','O'): continue
        for la in lig_atoms:
            if la.element.name not in ('N','O'): continue
            d=a.pos.dist(la.pos)
            if d<=3.5: no_pairs.append({'protein_atom':f'{r.name}{r.seqid.num}:{a.name}',
               'ligand_atom':la.name,'distance_A':round(d,3)})
struct_results['N_O_pairs_le_3_5A']=no_pairs

aligner=PairwiseAligner(); aligner.mode='global'; aligner.match_score=2; aligner.mismatch_score=-1; aligner.open_gap_score=-8; aligner.extend_gap_score=-0.3
for pid in ['4L00','5UT4']:
    target=gemmi.read_structure(str(PDB/f'{pid}.cif'))[0]['A']
    rr,seqr=chain_seq(refchain); tr,seqt=chain_seq(target)
    aln=aligner.align(seqr,seqt)[0]
    idx=aln.indices
    mapped={int(i):int(j) for i,j in zip(idx[0],idx[1]) if i>=0 and j>=0}
    # Superpose all aligned C-alpha positions, then transfer the ligand pose.
    fixed=[]; moving=[]
    for i,j in mapped.items():
      ra=rr[i].find_atom('CA','\0'); ta=tr[j].find_atom('CA','\0')
      if ra and ta: fixed.append(ra.pos); moving.append(ta.pos)
    X=np.array([[p.x,p.y,p.z] for p in moving]); Y=np.array([[p.x,p.y,p.z] for p in fixed])
    xc=X.mean(axis=0); yc=Y.mean(axis=0)
    U,s,Vt=np.linalg.svd((X-xc).T@(Y-yc)); D=np.eye(3); D[-1,-1]=np.linalg.det(U@Vt); R=U@D@Vt; t=yc-xc@R
    fit=np.sqrt(np.mean(np.sum(((X@R+t)-Y)**2,axis=1)))
    # A second, local superposition on the residues contacting the ligand gives
    # a more relevant pose transfer. It remains a rigid-coordinate prediction.
    local_fixed=[]; local_moving=[]
    for i,j in mapped.items():
      if rr[i].seqid.num not in {p for _,p in contacts}: continue
      ra=rr[i].find_atom('CA','\0'); ta=tr[j].find_atom('CA','\0')
      if ra and ta: local_fixed.append(ra.pos); local_moving.append(ta.pos)
    LX=np.array([[p.x,p.y,p.z] for p in local_moving]); LY=np.array([[p.x,p.y,p.z] for p in local_fixed])
    lxc=LX.mean(axis=0); lyc=LY.mean(axis=0)
    lU,ls,lVt=np.linalg.svd((LX-lxc).T@(LY-lyc)); lD=np.eye(3); lD[-1,-1]=np.linalg.det(lU@lVt)
    lR=lU@lD@lVt; lt=lyc-lxc@lR
    local_fit=np.sqrt(np.mean(np.sum(((LX@lR+lt)-LY)**2,axis=1)))
    diffs=[]
    for (rn,pos),d in sorted(contacts.items(),key=lambda x:x[1]):
      i=next((k for k,r in enumerate(rr) if r.seqid.num==pos),None)
      j=mapped.get(i) if i is not None else None
      if j is None: target_info={'aligned':False}
      else:
        target_info={'aligned':True,'residue':tr[j].name,'position':tr[j].seqid.num,
                     'same_aa':tr[j].name==rn}
      diffs.append({'TYK2':f'{rn}{pos}','TYK2_min_dist_A':round(d,3),**target_info})
    target_coords=[]
    for r,a in heavy_atoms(target):
      q=np.array([a.pos.x,a.pos.y,a.pos.z])@lR+lt
      target_coords.append((r,a,q))
    dmin=min(np.linalg.norm(np.array([la.pos.x,la.pos.y,la.pos.z])-q) for la in lig_atoms for r,a,q in target_coords)
    clashes=[]
    for r,a,q in target_coords:
      for la in lig_atoms:
        d=float(np.linalg.norm(np.array([la.pos.x,la.pos.y,la.pos.z])-q))
        if d<2.0: clashes.append({'residue':f'{r.name}{r.seqid.num}','protein_atom':a.name,'ligand_atom':la.name,'distance_A':round(d,3)})
    struct_results['comparators'][pid]={'aligned_CA_count':len(fixed),'global_CA_RMSD_A':round(float(fit),3),
        'contact_CA_count':len(local_fixed),'contact_CA_RMSD_A':round(float(local_fit),3),
        'transferred_ligand_min_heavy_atom_distance_A':round(float(dmin),3),
        'transferred_pose_clashes_lt_2A':clashes,'pocket_residue_mapping':diffs}

# Sequence-only comparison for JAK3, for which this workflow did not identify a
# suitable experimental JH2 coordinate set.
jak3_path=save('https://rest.uniprot.org/uniprotkb/P52333.fasta',RAW/'JAK3_P52333.fasta')
jak3_seq=''.join(jak3_path.read_text().splitlines()[1:])
ref_res,ref_seq=chain_seq(refchain)
seq_align=PairwiseAligner(); seq_align.mode='global'; seq_align.match_score=2; seq_align.mismatch_score=-1
seq_align.open_gap_score=-8; seq_align.extend_gap_score=-0.3
seq_align.target_end_gap_score=0; seq_align.target_left_gap_score=0; seq_align.target_right_gap_score=0
j3al=seq_align.align(ref_seq,jak3_seq)[0]
j3ix=j3al.indices
j3map={int(i):int(j) for i,j in zip(j3ix[0],j3ix[1]) if i>=0 and j>=0}
j3pocket=[]
for (rn,pos),d in sorted(contacts.items(),key=lambda x:x[1]):
    i=next((k for k,r in enumerate(ref_res) if r.seqid.num==pos),None)
    j=j3map.get(i) if i is not None else None
    j3pocket.append({'TYK2':f'{rn}{pos}','JAK3':(jak3_seq[j]+str(j+1)) if j is not None else 'gap',
                     'same_aa':bool(j is not None and jak3_seq[j]==seq1(rn))})
struct_results['JAK3_sequence_only_pocket_mapping']=j3pocket
if resolutions:
    struct_results['pdb_resolution_A']=resolutions[0]

# Compact variant evidence table derived from the two raw GWAS regional extracts.
selected=['rs35251378','rs34536443','rs12720356','rs2304256','rs2304257','rs280497']
fin_by_id={x['rsids']:x for x in fin_rows if x['rsids'] in selected}
gc_by_id={x['rsid']:x for x in gc_rows if x['rsid'] in selected}
effects=[]
for rs in selected:
 f=fin_by_id.get(rs); g=gc_by_id.get(rs)
 if not f: continue
 effects.append({'rsid':rs,'Finngen_ref':f['ref'],'Finngen_alt':f['alt'],'Finngen_beta_alt':float(f['beta']),
    'Finngen_se':float(f['sebeta']),'Finngen_p':float(f['pval']),'Finngen_AF_alt':float(f['af_alt']),
    'GCST90472771_effect_allele':g['effect_allele'] if g else None,
    'GCST90472771_beta':float(g['beta']) if g else None,'GCST90472771_se':float(g['se']) if g else None,
    'GCST90472771_p':g['p'] if g else None,'GCST_direction':g['direction'] if g else None,
    'effect_alleles_match':bool(g and g['effect_allele']==f['alt'])})

# Summarize Ensembl transcript annotations on canonical protein coordinates.
ann={}
for x in vep:
    tx=[]
    for c in x.get('transcript_consequences',[]):
        if c.get('gene_symbol')=='TYK2' and c.get('transcript_id','').split('.')[0]=='ENST00000525621':
            tx.append({'consequence':c.get('consequence_terms'),'aa':c.get('amino_acids'),
                       'protein_start':c.get('protein_start'),'codons':c.get('codons')})
    ann[x['id']]={'most_severe':x.get('most_severe_consequence'),'canonical_TYK2':tx}

summary={'source_region':'GRCh38 chr19:10,345,000-10,385,000','FinnGen_rows':len(fin_lines),
         'independent_GWAS_rows':len(gc_lines),'associations':effects,'Ensembl_VEP':ann,
         'LD_1000G_EUR':json.loads(ld_file.read_text()),'structure':struct_results}
(RESULTS/'evidence_summary.json').write_text(json.dumps(summary,indent=2))
print(json.dumps({'FinnGen_rows':len(fin_lines),'GCST_rows':len(gc_lines),'association_summary':effects,
                  'VEP':ann,'structure':struct_results},indent=2))
