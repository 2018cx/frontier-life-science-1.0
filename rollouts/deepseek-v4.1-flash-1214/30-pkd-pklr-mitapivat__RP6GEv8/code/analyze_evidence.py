#!/usr/bin/env python3
"""Reproducible quantitative analysis for PKLR / pyruvate kinase deficiency / mitapivat.
Reads only downloaded public raw records (or calls local parser).
Writes /app/analysis/tables/summary.json and markdown-friendly tables.
"""
import json, glob, re, shlex, math, os
from collections import Counter, defaultdict
import numpy as np
from scipy.stats import hypergeom
from Bio import Align

RAW='/app/data/raw'
OUT='/app/analysis/tables'
os.makedirs(OUT,exist_ok=True)

def load_clinvar():
    rows=[]
    for f in sorted(glob.glob(f'{RAW}/clinvar/esummary_*.json')):
        x=json.load(open(f))['result']
        rows += [x[i] for i in x['uids']]
    return rows

def class_group(d):
    if d in ('Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'): return 'P/LP'
    if d in ('Benign','Likely benign','Benign/Likely benign'): return 'B/LB'
    return d or 'missing'

def seq_from_fasta(path):
    return ''.join(l.strip() for l in open(path) if not l.startswith('>'))

# --- disease-target evidence ---
u=json.load(open(f'{RAW}/uniprot/P30613.json'))
R=seq_from_fasta(f'{RAW}/uniprot/P30613.fasta')
L=seq_from_fasta(f'{RAW}/uniprot/P30613-2.fasta')
assert len(R)==574 and len(L)==543
u_files = {
    'uniprot_accession': u['primaryAccession'],
    'uniprot_gene': u['genes'][0]['geneName']['value'],
    'uniprot_sequence_length': len(R),
    'uniprot_ec': u['proteinDescription']['recommendedName']['ecNumbers'][0]['value'],
    'uniprot_natural_variants': sum(f['type']=='Natural variant' for f in u['features']),
    'uniprot_CNSHA2_variants': sum('CNSHA2' in f.get('description','') for f in u['features'] if f['type']=='Natural variant'),
    'uniprot_PKHYP_variants': sum('PKHYP' in f.get('description','') for f in u['features'] if f['type']=='Natural variant'),
    'uniprot_CNSHA2_unique_positions': len({f['location']['start']['value'] for f in u['features'] if f['type']=='Natural variant' and 'CNSHA2' in f.get('description','')}),
}
# binding site annotations
bs=[f for f in u['features'] if f['type']=='Binding site']
u_files['uniprot_binding_site_features']=len(bs)
u_files['uniprot_substrate_binding_positions']=sorted({f['location']['start']['value'] for f in bs if f.get('ligand',{}).get('name')=='substrate'})
u_files['uniprot_FBP_binding_positions']=sorted({p for f in bs if f.get('ligand',{}).get('name')=='beta-D-fructose 1,6-bisphosphate' for p in range(f['location']['start']['value'],f['location']['end']['value']+1)})
u_files['uniprot_activity_regulation']=[c['texts'][0]['value'] for c in u['comments'] if c['commentType']=='ACTIVITY REGULATION']

cv=load_clinvar()
u_files['clinvar_record_count']=len(cv)
u_files['clinvar_unique_measure_ids']=len({r['variation_set'][0]['measure_id'] for r in cv if r.get('variation_set')})
u_files['clinvar_germline_class_groups']=dict(Counter(class_group(r['germline_classification']['description']) for r in cv))
u_files['clinvar_plp_count']=sum(class_group(r['germline_classification']['description'])=='P/LP' for r in cv)
u_files['clinvar_pk_deficiency_trait_records']=sum(any(t.get('trait_name')=='Deficiency of pyruvate kinase' for t in r['germline_classification'].get('trait_set',[])) for r in cv)
u_files['clinvar_pk_deficiency_trait_plp']=sum(any(t.get('trait_name')=='Deficiency of pyruvate kinase' for t in r['germline_classification'].get('trait_set',[])) and class_group(r['germline_classification']['description'])=='P/LP' for r in cv)

# genomic coordinates from Ensembl lookup
ens=json.load(open(f'{RAW}/ensembl_lookup.json'))
u_files['ensembl_build']=ens['assembly_name'];u_files['ensembl_chr']=ens['seq_region_name']
u_files['ensembl_gene']=ens['id'];u_files['ensembl_span']=[ens['start'],ens['end']]
u_files['ensembl_canonical_transcript']=ens['canonical_transcript'];u_files['ensembl_transcripts']=len(ens['Transcript'])


# NCBI Gene reference metadata (exon count / RefSeq summary)
ng=json.load(open(f'{RAW}/gene_5313.json'))['result']['5313']
u_files['ncbi_gene_id']=ng['uid']; u_files['ncbi_exon_count']=ng['genomicinfo'][0]['exoncount']; u_files['ncbi_description']=ng['description']

# GTEx median tissue expression
g=json.load(open(f'{RAW}/gtex_public.json'))['data']
u_files['gtex_dataset']=g[0]['datasetId'];u_files['gtex_unit']=g[0]['unit'];u_files['gtex_tissue_count']=len(g)
u_files['gtex_top_tissues']=[(r['tissueSiteDetailId'],r['median']) for r in sorted(g,key=lambda z:-z['median'])[:5]]
for t in ('Liver','Kidney_Cortex','Whole_Blood','Spleen'):
    hit=[r['median'] for r in g if r['tissueSiteDetailId']==t]
    u_files[f'gtex_{t}_median']=hit[0] if hit else None

# HPA single cell / bulk summary
h=json.load(open(f'{RAW}/hpa'))
u_files['hpa_tissue_specific_nTPM']=h['RNA tissue specific nTPM']
u_files['hpa_single_cell_specific_nCPM']=h['RNA single cell type specific nCPM']
u_files['hpa_single_cell_specificity']=h['RNA single cell type specificity']

# --- drug molecular identity ---
pc=json.load(open(f'{RAW}/pubchem/mitapivat_properties.json'))['PropertyTable']['Properties'][0]
ccd=json.load(open(f'{RAW}/rcsb_chem.json'))['chem_comp']
drug={
 'pubchem_cid': pc['CID'], 'formula': pc['MolecularFormula'], 'mw': pc['MolecularWeight'],
 'iupac': pc['IUPACName'], 'inchikey': pc['InChIKey'], 'smiles': pc['SMILES'],
 'exact_mass': pc['ExactMass'], 'tpsa': pc['TPSA'], 'h_donors': pc['HBondDonorCount'], 'h_acceptors': pc['HBondAcceptorCount'],
 'rotatable_bonds': pc['RotatableBondCount'], 'rcsb_ccd_id':'WV2', 'rcsb_ccd_formula':ccd['formula'].replace(' ',''),
 'rcsb_ccd_name':ccd['name']}

# Independently canonicalize the downloaded PubChem and RCSB ligand structures
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
m_pc=Chem.MolFromMolFile(f'{RAW}/pubchem/mitapivat_3d.sdf',removeHs=True,sanitize=True)
m_rcsb=Chem.MolFromMolFile(f'{RAW}/rcsb/WV2_ideal.sdf',removeHs=True,sanitize=True)
drug['rdkit_pubchem_atoms']=m_pc.GetNumAtoms(); drug['rdkit_pubchem_formula']=rdMolDescriptors.CalcMolFormula(m_pc); drug['rdkit_pubchem_inchikey']=Chem.MolToInchiKey(m_pc)
drug['rdkit_rcsb_atoms']=m_rcsb.GetNumAtoms(); drug['rdkit_rcsb_formula']=rdMolDescriptors.CalcMolFormula(m_rcsb); drug['rdkit_rcsb_inchikey']=Chem.MolToInchiKey(m_rcsb)
drug['rdkit_identical_structure']=(Chem.MolToInchiKey(m_pc)==Chem.MolToInchiKey(m_rcsb))

# --- direct PKLR assays involving mitapivat ---
assaysum=json.load(open(f'{RAW}/pubchem/mitapivat_assaysummary.json'))['Table']
cols=assaysum['Columns']['Column']
arows=[dict(zip(cols,r['Cell'])) for r in assaysum['Row']]
pklr_rows=[r for r in arows if r.get('Target Accession')=='P30613' or r.get('Target GeneID')=='5313']
pkm_rows=[r for r in arows if r.get('Target Accession')=='P14618' or r.get('Target GeneID')=='5315']
# Compound assay summary only returns rows where this compound was tested in indexed assays; collect target assay metadata counts
assay_s=[]
for f in glob.glob(f'{RAW}/bioassay/PKLR_aids_summary_*.json'):
    assay_s += json.load(open(f))['AssaySummaries']['AssaySummary']
drug['pk_assays_returned']=len(assay_s)
drug['pk_assays_direct_P30613']=sum(any(t.get('Accession')=='P30613' for t in a.get('Target',[])) for a in assay_s)
drug['mitapivat_pklr_rows']=pklr_rows
drug['mitapivat_pkm_rows']=pkm_rows

# --- structural analysis ---
def alignment_map(s1,s2):
    a=Align.PairwiseAligner();a.mode='global';a.match_score=2;a.mismatch_score=-1;a.open_gap_score=-10;a.extend_gap_score=-.5
    al=a.align(s1,s2)[0];m={}
    for (ls,le),(rs,re) in zip(al.aligned[0],al.aligned[1]):
        if le-ls==re-rs:
            for i in range(le-ls):m[ls+i]=rs+i
    return m
l2r=alignment_map(L,R)

def parse_cif_atoms(path,mapl=None):
    atoms=[]; wv=[]
    for line in open(path):
        if not line.startswith(('ATOM','HETATM')): continue
        x=shlex.split(line)
        xyz=np.array([float(x[10]),float(x[11]),float(x[12])])
        if x[5]=='WV2':
            wv.append((x[6],x[3],xyz))
        elif x[0]=='ATOM' and x[8]!='.':
            seq=int(x[8]); rpos=int(mapl[seq-1]+1) if mapl else seq
            atoms.append((x[6],rpos,x[5],xyz))
    return atoms,wv

atoms1,wv1=parse_cif_atoms(f'{RAW}/rcsb/8XFD.cif',l2r)
atoms2,wv2=parse_cif_atoms(f'{RAW}/rcsb/9WDO.cif')
struct={}
for cut in (4.5,5.0):
    cps={}
    for name,atoms,wv in [('8XFD',atoms1,wv1),('9WDO',atoms2,wv2)]:
        s=set()
        for asym,rpos,res,xyz in atoms:
            if min(float(np.linalg.norm(xyz-ww[2])) for ww in wv)<=cut: s.add(int(rpos))
        cps[name]=sorted(s)
    struct[f'contacts_{cut}A_8XFD_R_numbering']=cps['8XFD']
    struct[f'contacts_{cut}A_9WDO_R_numbering']=cps['9WDO']
    struct[f'shared_contacts_{cut}A']=sorted(set(cps['8XFD'])&set(cps['9WDO']))
pocket15=struct['contacts_5.0A_8XFD_R_numbering']
# disease variant enrichment in this structural pocket (unique protein positions)
dispos={f['location']['start']['value'] for f in u['features'] if f['type']=='Natural variant' and 'CNSHA2' in f.get('description','')}
N=len(R); n=len(pocket15); K=len(dispos); k=len(dispos & set(pocket15))
struct['pocket15']=pocket15
struct['pocket15_disease_variant_positions']=sorted(dispos & set(pocket15))
struct['pocket15_enrichment']={
    'protein_positions':N,'disease_positions':K,'pocket_positions':n,'overlap':k,
    'expected_overlap':K*n/N,'hypergeom_p_ge_observed':float(hypergeom.sf(k-1,N,K,n))}
# distance from ligand to canonical FBP/active-site residues, and closest FBP/Mg
struct['ligand_atom_counts']={pdb:len({z[1] for z in (wv1 if pdb=='8XFD' else wv2)}) for pdb in ('8XFD','9WDO')}
# Third experimental complex (14CK) mapped from its construct sequence through L-type to R-type
e14=json.load(open(f'{RAW}/rcsb/14CK_entity1.json'))
s14=e14['entity_poly']['pdbx_seq_one_letter_code_can'].replace('\n','')
s2l=alignment_map(s14,L)
s2r={i:l2r[l] for i,l in s2l.items() if l in l2r}
a14,w14=parse_cif_atoms(f'{RAW}/rcsb/14CK.cif',s2r)
for cut in (4.5,5.0):
    s14c=set()
    for asym,rpos,res,xyz in a14:
        if min(float(np.linalg.norm(xyz-ww[2])) for ww in w14)<=cut: s14c.add(int(rpos))
    struct[f'contacts_{cut}A_14CK_R_numbering']=sorted(s14c)
    struct[f'shared_contacts_{cut}A_three_structures']=sorted(set(struct[f'contacts_{cut}A_8XFD_R_numbering']) & set(struct[f'contacts_{cut}A_9WDO_R_numbering']) & s14c)

# structure citation/quality fields
for pdb in ('8XFD','14CK','9WDO','9WDQ','9WDR','9WDT','9VXP','9WEZ'):
    e=json.load(open(f'{RAW}/rcsb/{pdb}_entry.json'))
    struct[pdb]={'title':e['struct']['title'],'method':e['exptl'][0]['method'],'resolution_A':e.get('rcsb_entry_info',{}).get('resolution_combined')}
    if e.get('refine'):
        r=e['refine'][0]
        struct[pdb]['Rwork']=r.get('ls_R_factor_R_work');struct[pdb]['Rfree']=r.get('ls_R_factor_R_free')
# Ligand-chain interface contacts and distances to co-bound ligands in 8XFD
def cif_objects(path):
    prot=[]; wv=[]; fbp=[]; mg=[]
    for line in open(path):
        if not line.startswith(('ATOM','HETATM')): continue
        x=shlex.split(line); xyz=np.array([float(x[10]),float(x[11]),float(x[12])])
        if x[5]=='WV2': wv.append((x[6],x[3],xyz))
        elif x[5]=='FBP': fbp.append(xyz)
        elif x[5]=='MG': mg.append(xyz)
        elif x[0]=='ATOM': prot.append((x[6],xyz))
    return prot,wv,fbp,mg
for pdb in ('8XFD','9WDO'):
    prot,wv,fbp,mg=cif_objects(f'{RAW}/rcsb/{pdb}.cif')
    lct=defaultdict(set)
    for lchain,aname,xyz in wv:
        for pchain,pcoords in prot:
            if float(np.linalg.norm(xyz-pcoords))<=4.5: lct[lchain].add(pchain)
    struct[f'{pdb}_ligand_chain_contacts_4.5A']={k:sorted(v) for k,v in lct.items()}
prot8,wv8,fbp8,mg8=cif_objects(f'{RAW}/rcsb/8XFD.cif')
struct['8XFD_min_WV2_FBP_atom_distance_A']=min(float(np.linalg.norm(a-b)) for _,_,a in wv8 for b in fbp8)
struct['8XFD_min_WV2_Mg_atom_distance_A']=min(float(np.linalg.norm(a-b)) for _,_,a in wv8 for b in mg8)
for pdb in ('8XFD','14CK','9WDO','9WDQ','9WDR','9WDT'):
    ent=json.load(open(f'{RAW}/rcsb/{pdb}_entity1.json'))
    struct[pdb]['rcsb_mutation_count']=ent['entity_poly'].get('rcsb_mutation_count')

# count ligand copies from raw coordinate
for pdb in ('8XFD','14CK','9WDO','9WDQ','9WDR','9WDT'):
    counts=Counter()
    for line in open(f'{RAW}/rcsb/{pdb}.cif'):
        if line.startswith(('ATOM','HETATM')):
            x=shlex.split(line)
            if x[5]=='WV2':counts[x[6]]+=1
    struct[pdb]['WV2_ligand_copies']=len(counts)

out={'disease_target':u_files,'drug_identity':drug,'structure':struct}
json.dump(out,open(f'{OUT}/summary.json','w'),indent=2,sort_keys=True)
print(json.dumps(out,indent=2,sort_keys=True)[:30000])
