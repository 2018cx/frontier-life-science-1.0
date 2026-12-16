#!/usr/bin/env python3
"""Classify ClinVar GLA variants and map protein positions to the WT GLA structure."""
import re, json, copy, os
import numpy as np, pandas as pd
from scipy import stats
from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB.SASA import ShrakeRupley
from Bio import SeqIO

OUT='/app/analysis/results'; RAW='/app/analysis/raw'
P_LP={'Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'}
B_LB={'Benign','Likely benign','Benign/Likely benign'}
POCKET=[47,92,93,134,142,168,170,203,207,227,231]
MAX_ASA={'ALA':129,'ARG':274,'ASN':195,'ASP':193,'CYS':167,'GLU':223,'GLN':225,'GLY':104,
         'HIS':224,'ILE':197,'LEU':201,'LYS':236,'MET':224,'PHE':240,'PRO':159,'SER':155,
         'THR':172,'TRP':285,'TYR':263,'VAL':174}
AA3={'Ala':'A','Arg':'R','Asn':'N','Asp':'D','Cys':'C','Gln':'Q','Glu':'E','Gly':'G','His':'H','Ile':'I',
     'Leu':'L','Lys':'K','Met':'M','Phe':'F','Pro':'P','Ser':'S','Thr':'T','Trp':'W','Tyr':'Y','Val':'V','Ter':'*'}

def p_expr(title):
    m=re.search(r'\((p\.[^)]+)\)',str(title))
    return m.group(1) if m else None

def positions(expr):
    if not expr: return []
    # Stop-codon HGVS positions are not amino-acid coordinates and cannot map to
    # the experimental protein structure.
    return [int(pos) for aa,pos in re.findall(r'([A-Z][a-z]{2})(\d+)',expr) if aa!='Ter']

def classify(row):
    expr=p_expr(row.title)
    cons={x.strip().replace(' ','_') for x in str(row.molecular_consequences).split(';')}
    if expr:
        low=expr.lower()
        if 'fs' in low: return 'frameshift'
        if '=' in expr: return 'synonymous'
        if expr.startswith('p.Ter'): return 'stop_lost'
        if 'Ter' in expr: return 'stop_gained'
        if any(x in low for x in ['delins','del','ins','dup']): return 'inframe_indel'
        if expr in ('p.Met1?','p.Met1Leu','p.Met1Val','p.Met1Thr','p.Met1Ile'): return 'start_lost'
        if '?' in expr: return 'unknown_protein_effect'
        return 'missense'
    # Without a MANE protein HGVS, do not inherit consequence terms from overlapping
    # read-through transcripts. Classify from the MANE cDNA coordinate instead.
    m=re.search(r':(c\.[^ ]+)',str(row.title))
    c=m.group(1) if m else ''
    if '*' in c or re.match(r'c\.-',c): return 'UTR'
    offsets=[abs(int(x)) for x in re.findall(r'[+-](\d+)',c)]
    if offsets:
        if any(x<=2 for x in offsets): return 'splice_site'
        # A cDNA change that crosses an exon/intron boundary is kept separate from
        # deep intronic variation; the protein consequence is unresolved.
        if '_' in c or any(x<=8 for x in offsets): return 'splice_region_or_boundary'
        return 'deep_intronic'
    if 'initiator_codon_variant' in cons: return 'start_lost'
    return 'coding_effect_unresolved'

# ClinVar records
cv=pd.read_csv(f'{OUT}/clinvar_gla_records.tsv',sep='\t')
cv['is_mane_small']=cv.title.str.contains(r'NM_000169\.3\(GLA\)',regex=True,na=False)
cv['p_expr']=cv.title.map(p_expr)
cv['protein_positions']=cv.p_expr.map(lambda x:';'.join(map(str,positions(x))))
cv['variant_class']=cv.apply(classify,axis=1)
cv['criteria_provided']=cv.review_status.fillna('').str.startswith('criteria provided')
cv['is_PLP']=cv.germline_classification.isin(P_LP)
cv['is_BLB']=cv.germline_classification.isin(B_LB)
cv['fabry_trait']=cv.traits.str.contains('Fabry',case=False,na=False)
cv.to_csv(f'{OUT}/clinvar_gla_classified.tsv',sep='\t',index=False)

small=cv[cv.is_mane_small].copy()
print('ClinVar GLA records',len(cv),'MANE-titled small variants',len(small))
for name,mask in [('P/LP',small.is_PLP),('P/LP criteria',small.is_PLP&small.criteria_provided),
                  ('P/LP criteria + Fabry',small.is_PLP&small.criteria_provided&small.fabry_trait),
                  ('P/LP multi-submitter',small.is_PLP&small.review_status.eq('criteria provided, multiple submitters, no conflicts')),
                  ('B/LB criteria',small.is_BLB&small.criteria_provided)]:
    x=small[mask]
    print(f'\n{name}: records={len(x)} unique_accessions={x.accession.nunique()} unique_positions={len(set(sum([positions(e) for e in x.p_expr],[])))}')
    print(x.variant_class.value_counts().to_string())
    print('review:',x.review_status.value_counts().to_string())

# One row per affected protein position.
posrows=[]
for _,r in small.iterrows():
    for p in positions(r.p_expr):
        posrows.append(dict(accession=r.accession,title=r.title,germline_classification=r.germline_classification,
            review_status=r.review_status,criteria_provided=r.criteria_provided,is_PLP=r.is_PLP,is_BLB=r.is_BLB,
            fabry_trait=r.fabry_trait,variant_class=r.variant_class,p_expr=r.p_expr,position=p))
pos=pd.DataFrame(posrows)
pos.to_csv(f'{OUT}/clinvar_gla_position_map.tsv',sep='\t',index=False)

# Structure: WT 3S5Y, chain A, protein-only SASA in the biological dimer.
parser=MMCIFParser(QUIET=True); model=parser.get_structure('3S5Y',f'{RAW}/rcsb_cif/3S5Y.cif')[0]
chain=model['A']; ligand=next(r for r in chain if r.resname=='DGJ')
lig_atoms=[a for a in ligand if a.element!='H']
# Minimum heavy-atom distance to DGJ for every resolved residue.
struct=[]
for r in chain:
    if r.id[0]!=' ': continue
    ds=[float(np.linalg.norm(a.coord-la.coord)) for a in r.get_atoms() if a.element!='H' for la in lig_atoms]
    struct.append(dict(position=r.id[1],resname=r.resname,min_distance_to_DGJ_A=min(ds)))
struct=pd.DataFrame(struct)
# SASA after removing all hetero atoms, keeping both protein chains.
m=copy.deepcopy(model)
for ch in list(m):
    for r in list(ch):
        if r.id[0]!=' ': ch.detach_child(r.id)
ShrakeRupley().compute(m,level='R')
sasa={r.id[1]:float(r.sasa) for r in m['A'] if r.id[0]==' '}
struct['SASA_A2']=struct.position.map(sasa)
struct['relative_SASA']=struct.apply(lambda r:r.SASA_A2/MAX_ASA[r.resname],axis=1)
struct['buried_relSASA_lt_0p2']=struct.relative_SASA<0.2
struct['pocket_contact_4A']=struct.min_distance_to_DGJ_A<=4.0
struct['near_pocket_8A']=struct.min_distance_to_DGJ_A<=8.0
struct.to_csv(f'{OUT}/gla_3S5Y_chainA_residue_features.tsv',sep='\t',index=False)
print('\nStructure coverage chain A residues',len(struct),'range',struct.position.min(),struct.position.max())
print('Pocket contact residues',struct[struct.pocket_contact_4A][['position','resname','min_distance_to_DGJ_A']].to_dict('records'))

# Population missense positions from gnomAD MANE transcript.
gn=pd.read_csv(f'{OUT}/gnomad_gla_mane_variants.tsv',sep='\t')
gnm=gn[gn.consequence=='missense_variant'].copy()
gnm['position']=gnm.hgvsp.map(lambda x:int(re.search(r'([A-Z][a-z]{2})(\d+)',str(x)).group(2)))
gnm.to_csv(f'{OUT}/gnomad_gla_missense_positions.tsv',sep='\t',index=False)

# Unique-position sets for structural enrichment.
sets={
 'PLP_missense':set(pos[pos.is_PLP&pos.criteria_provided&(pos.variant_class=='missense')].position),
 'BLB_missense':set(pos[pos.is_BLB&pos.criteria_provided&(pos.variant_class=='missense')].position),
 'gnomAD_missense':set(gnm.position),
 'PLP_all':set(pos[pos.is_PLP&pos.criteria_provided].position),
 'BLB_all':set(pos[pos.is_BLB&pos.criteria_provided].position),
}
resolved=set(struct.position)
summary=[]; tests=[]
for name,S in sets.items():
    Sres=S&resolved
    x=struct[struct.position.isin(Sres)]
    summary.append(dict(set=name,n_positions=len(S),n_resolved=len(Sres),n_unresolved=len(S-resolved),
        n_buried=int(x.buried_relSASA_lt_0p2.sum()),fraction_buried=x.buried_relSASA_lt_0p2.mean(),
        n_pocket_4A=int(x.pocket_contact_4A.sum()),n_near_pocket_8A=int(x.near_pocket_8A.sum()),
        median_distance_to_DGJ_A=x.min_distance_to_DGJ_A.median(),mean_distance_to_DGJ_A=x.min_distance_to_DGJ_A.mean()))
pd.DataFrame(summary).to_csv(f'{OUT}/variant_structure_set_summary.tsv',sep='\t',index=False)
print('\nUnique-position structural summaries')
print(pd.DataFrame(summary).to_string(index=False))

# Fisher and Mann-Whitney tests against controls.
def fisher(a,b,field):
    A=struct[struct.position.isin(sets[a])]; B=struct[struct.position.isin(sets[b])]
    table=[[int(A[field].sum()),int((~A[field]).sum())],[int(B[field].sum()),int((~B[field]).sum())]]
    odds,p=stats.fisher_exact(table)
    return odds,p,table
for a,b in [('PLP_missense','BLB_missense'),('PLP_missense','gnomAD_missense'),('PLP_all','BLB_all')]:
    for field in ['buried_relSASA_lt_0p2','pocket_contact_4A','near_pocket_8A']:
        odds,p,table=fisher(a,b,field)
        tests.append(dict(case=a,control=b,feature=field,odds_ratio=odds,p_value=p,table=str(table)))
    A=struct[struct.position.isin(sets[a])].min_distance_to_DGJ_A; B=struct[struct.position.isin(sets[b])].min_distance_to_DGJ_A
    u,p=stats.mannwhitneyu(A,B,alternative='two-sided')
    tests.append(dict(case=a,control=b,feature='distance_to_DGJ',odds_ratio=np.nan,p_value=p,
                      table=f'median {A.median():.3f} vs {B.median():.3f}; n {len(A)} vs {len(B)}'))
pd.DataFrame(tests).to_csv(f'{OUT}/variant_structure_tests.tsv',sep='\t',index=False)
tests_df=pd.DataFrame(tests)
tests_df['p_bonferroni_4']=tests_df.p_value.clip(upper=1)*4
tests_df.to_csv(f'{OUT}/variant_structure_tests.tsv',sep='\t',index=False)
print('\nEnrichment tests')
print(tests_df.to_string(index=False))

# Spatial clustering permutation: mean nearest-neighbor CA distance among unique positions.
coords={r.id[1]:r['CA'].coord for r in chain if r.id[0]==' ' and 'CA' in r}
allpos=np.array(sorted(coords)); coordmat=np.array([coords[p] for p in allpos])
rng=np.random.default_rng(20261215)
perm=[]
for name in ['PLP_missense','BLB_missense','gnomAD_missense']:
    S=np.array(sorted(sets[name]&set(coords)))
    def nnd(points):
        d=np.linalg.norm(points[:,None,:]-points[None,:,:],axis=2); np.fill_diagonal(d,np.inf)
        return d.min(axis=1).mean()
    obs=nnd(np.array([coords[p] for p in S])); null=[]
    for _ in range(20000):
        idx=rng.choice(len(allpos),size=len(S),replace=False); null.append(nnd(coordmat[idx]))
    null=np.array(null); p=(np.sum(null<=obs)+1)/(len(null)+1)
    perm.append(dict(set=name,n=len(S),observed_mean_nearest_neighbor_A=obs,null_mean_A=null.mean(),null_sd_A=null.std(),p_lower_tail=p))
pd.DataFrame(perm).to_csv(f'{OUT}/variant_spatial_clustering_permutation.tsv',sep='\t',index=False)
perm_df=pd.DataFrame(perm)
perm_df['p_bonferroni_4']=perm_df.p_lower_tail.clip(upper=1)*4
perm_df.to_csv(f'{OUT}/variant_spatial_clustering_permutation.tsv',sep='\t',index=False)
print('\nSpatial clustering permutation')
print(perm_df.to_string(index=False))

# Pathogenic variation at the experimentally observed migalastat pocket.
pocket=pos[pos.is_PLP&pos.criteria_provided&pos.position.isin(POCKET)].sort_values(['position','accession'])
pocket.to_csv(f'{OUT}/pathogenic_variants_at_migalastat_pocket.tsv',sep='\t',index=False)
print('\nP/LP records at migalastat pocket residues',len(pocket),'unique residues',pocket.position.nunique())
print(pocket[['position','variant_class','p_expr','accession','germline_classification','review_status']].to_string(index=False))
