#!/usr/bin/env python3
"""Structure- and data-based checks of mavacamten -> human cardiac myosin."""
import json,gzip,tempfile,os,glob,hashlib,collections,re,math
import numpy as np
from rdkit import Chem
from rdkit.Chem import inchi, Descriptors, rdMolDescriptors
from Bio.PDB import MMCIFParser

out={}
# Identity: PubChem record and PDB chemical component dictionary for XB2.
def molinfo(path,is_sdf=True):
    if is_sdf:
        m=Chem.MolFromMolFile(path,removeHs=False)
    else:
        m=None
    return {'inchikey':inchi.MolToInchiKey(m),'smiles':Chem.MolToSmiles(Chem.RemoveHs(m)),
            'formula':rdMolDescriptors.CalcMolFormula(m),'molecular_weight':Descriptors.MolWt(m),
            'heavy_atoms':m.GetNumHeavyAtoms()}
pub=molinfo('/app/data/raw/pubchem_mavacamten_3d.sdf')
rcsb=molinfo('/app/data/raw/ligand_XB2_ideal.sdf')
pchem=json.load(open('/app/data/raw/pubchem_mavacamten_assays.json'))
# assay summary: count mavacamten CIDs present and extract myosin assays verbatim by assay text
rows=pchem.get('Table',{}).get('Row',[])
myosin_rows=[]
for obj in rows:
    vals=next(iter(obj.values()))
    v=dict(zip(['AID','Panel Member ID','SID','CID','Activity Outcome','Target Accession','Target GeneID','Activity Value [uM]','Activity Name','Assay Name','Assay Type','PubMed ID','RNAi'],vals))
    if re.search(r'myosin|hypertrophic cardiomyopathy',v['Assay Name'],re.I):
        myosin_rows.append(v)
out['identity']={'pubchem':pub,'rcsb_component_XB2':rcsb,'exact_inchikey_match':pub['inchikey']==rcsb['inchikey'],
                 'pubchem_cid':117761397,'rcsb_comp_id':'XB2'}
print('IDENTITY',json.dumps(out['identity']))
print('PUBCHEM_MYOSIN_ASSAY_ROWS',len(myosin_rows))
for v in myosin_rows:
    print(' ',{k:v[k] for k in ['AID','Activity Outcome','Target Accession','Target GeneID','Activity Value [uM]','Activity Name','Assay Name','Assay Type','PubMed ID']})

# Structure contacts in the deposited atomic coordinates.
u=json.load(open('/app/data/raw/uniprot_P12883.json')); useq=u['sequence']['value']
aa3to1={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
def load_cif(pdbid):
    txt=gzip.open(f'/app/data/raw/{pdbid}.cif.gz','rt').read(); f=tempfile.NamedTemporaryFile('w',suffix='.cif',delete=False);f.write(txt);f.close()
    try:return MMCIFParser(QUIET=True).get_structure(pdbid,f.name)
    finally:os.unlink(f.name)
structs={}
for pdbid in ['8QYR','9GZ2','8QYQ']:
    s=load_cif(pdbid);model=next(s.get_models());ligs=[];prot=[]
    for chain in model:
        for r in chain:
            if isinstance(r.id,tuple) and r.resname=='XB2':ligs.append((chain.id,r))
            if isinstance(r.id,tuple) and r.id[0]==' ':prot.append((chain.id,r))
    copies=[]
    for lc,l in ligs:
        la=np.array([a.coord for a in l.get_atoms() if a.element!='H'])
        cont=[]
        for ch,r in prot:
            if ch!=lc:continue
            ra=np.array([a.coord for a in r.get_atoms() if a.element!='H'])
            d=float(np.linalg.norm(la[:,None,:]-ra[None,:,:],axis=2).min())
            if d<=5.0:cont.append({'resnum':r.id[1],'resname':r.resname,'min_dist_A':round(d,3)})
        cont.sort(key=lambda x:x['min_dist_A'])
        mism=[x['resnum'] for x in cont if x['resnum']<=len(useq) and aa3to1.get(x['resname'])!=useq[x['resnum']-1]]
        # distances from XB2 to bound ADP and Mg/phosphate
        other={}
        for r in [x for x in model[lc] if x.resname in ('ADP','BEF','VO4','PO4','MG')]:
            ra=np.array([a.coord for a in r.get_atoms() if a.element!='H'])
            other[r.resname]=round(float(np.linalg.norm(la[:,None,:]-ra[None,:,:],axis=2).min()),3)
        copies.append({'ligand_resnum':l.id[1],'contacts_5A':cont,'min_distance_to_bound_ligands_A':other,'numbering_mismatches':mism})
    structs[pdbid]={'copies':copies}
    print('STRUCTURE',pdbid,'XB2 copies',len(copies),'contact counts',[len(c['contacts_5A']) for c in copies],
          'common',sorted(set.intersection(*[set(x['resnum'] for x in c['contacts_5A']) for c in copies])) if copies else [],
          'nearest_other',[c['min_distance_to_bound_ligands_A'] for c in copies])
out['structures']=structs

# Compare human P12883 and bovine Q9BE39 sequence identity for interpreting bovine pre-powerstroke structures.
human=useq; bovine=json.load(open('/app/data/raw/uniprot_Q9BE39.json'))['sequence']['value']
from Bio import Align
al=Align.PairwiseAligner();al.mode='global';al.match_score=1;al.mismatch_score=0;al.open_gap_score=-1;al.extend_gap_score=0
a=al.align(human,bovine)[0]
matches=sum(x==y for x,y in zip(a[0],a[1]) if x!='-' and y!='-');cols=sum(x!='-' or y!='-' for x,y in zip(a[0],a[1]))
out['species_identity']={'human_P12883':len(human),'bovine_Q9BE39':len(bovine),'aligned_columns':cols,'identities':matches,'identity_fraction':matches/cols}
print('SPECIES_IDENTITY',out['species_identity'])

# Relationship of mavacamten pocket to HCM pathogenic missense positions in ClinVar.
strong=set();allplp=set();count=collections.Counter()
for line in open('/app/data/raw/clinvar_myh7_esummaries.jsonl'):
 d=json.loads(line)['record'];gc=d.get('germline_classification') or {};desc=gc.get('description','')
 if desc not in ('Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'):continue
 trs='; '.join(t.get('trait_name','') for t in gc.get('trait_set') or [])
 if not re.search(r'hypertrophic cardiomyopathy',trs,re.I):continue
 m=re.match(r'([A-Z*])(\d+)',d.get('protein_change') or '')
 if not m:continue
 n=int(m.group(2));allplp.add(n)
 if gc.get('review_status') in ('reviewed by expert panel','criteria provided, multiple submitters, no conflicts'):strong.add(n)
# 8QYR contact positions from first/only copy
contacts8=structs['8QYR']['copies'][0]['contacts_5A'];cp={x['resnum'] for x in contacts8}
structs['clinvar_overlap']={
 'unique_HCM_PLP_missense_positions':len(allplp),
 'strong_review_HCM_PLP_positions':len(strong),
 'within_5A_of_XB2_any_HCM_PLP':sorted(cp & allplp),
 'within_5A_of_XB2_strong_review_PLP':sorted(cp & strong),
 'contact_positions_not_HCM_PLP':sorted(cp - allplp)}
print('CLINVAR_OVERLAP',structs['clinvar_overlap'])

json.dump(out,open('/app/analysis/results_mavacamten_link.json','w'),indent=2,default=str)
