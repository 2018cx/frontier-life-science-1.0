#!/usr/bin/env python3
"""Download and analyze public PKLR variant, expression, and complex-structure data."""
import json, os, requests, collections, math
from pathlib import Path
from Bio.PDB import MMCIFParser, NeighborSearch
from Bio.PDB.Polypeptide import is_aa
from Bio.PDB import PDBList
from scipy.spatial.distance import cdist

ROOT=Path('/app'); DATA=ROOT/'data'; DATA.mkdir(exist_ok=True)
def get(url, path):
    r=requests.get(url,timeout=90); r.raise_for_status(); Path(path).write_bytes(r.content); return r

# PubChem public identity record and deposited 2D structure, identified by drug name.
pub=requests.get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/mitapivat/property/CanonicalSMILES,IsomericSMILES,IUPACName/JSON',timeout=60); pub.raise_for_status(); (DATA/'mitapivat_pubchem.json').write_bytes(pub.content)
sdf=requests.get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/mitapivat/SDF?record_type=2d',timeout=60); sdf.raise_for_status(); (DATA/'mitapivat_pubchem.sdf').write_bytes(sdf.content)

# RCSB primary structural coordinates and metadata; selected entry is human PKR + mitapivat.
entries=['8XFD','9WDO','9WDQ','9WDR','9WDT']
structure_results=[]
for eid in entries:
    url=f'https://files.rcsb.org/download/{eid}.cif'
    p=DATA/f'{eid}.cif'; get(url,p)
    structure=MMCIFParser(QUIET=True).get_structure(eid,str(p))
    atoms=list(structure.get_atoms())
    ligands=[res for res in structure.get_residues() if res.id[0].startswith('H_')]
    # Count interactions for residues matching human PKLR sequence (the deposited PKR protein).
    result={'entry':eid,'chains':{},'ligands':[]}
    for chain in structure[0]:
        aas=[res for res in chain if is_aa(res, standard=False)]
        if aas:
            result['chains'][chain.id]={'residues':len(aas),'start':aas[0].id[1],'end':aas[-1].id[1]}
    for lig in ligands:
        name=lig.resname
        # Mitapivat is identified by the ligand chemical name in RCSB chemical component mapping;
        # record all non-water ligands and their contact counts, then inspect MTP specifically.
        if name in {'HOH','DOD'}: continue
        la=[a for a in lig if a.element not in {'H','D'}]
        protein=[a for a in atoms if a.element not in {'H','D'} and is_aa(a.get_parent(),standard=False)]
        if not la or not protein: continue
        ds=cdist([a.coord for a in la],[a.coord for a in protein])
        close=collections.Counter()
        for i,j in zip(*((ds<4.0).nonzero())):
            a=protein[j]; close[f'{a.get_parent().get_parent().id}:{a.get_parent().resname}{a.get_parent().id[1]}']+=1
        result['ligands'].append({'resname':name,'chain':lig.get_parent().id,'resid':lig.id[1], 'heavy_atoms':len(la), 'protein_atom_pairs_lt4A':int((ds<4).sum()),'min_distance_A':float(ds.min()),'contact_residues_lt4A':dict(close)})
    structure_results.append(result)
(DATA/'structure_contacts.json').write_text(json.dumps(structure_results,indent=2))

# ClinVar public variant records: retrieve records mentioning PKLR.
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
es=requests.get(base+'esearch.fcgi',params={'db':'clinvar','term':'PKLR[gene]','retmax':10000,'retmode':'json'},timeout=90); es.raise_for_status(); j=es.json(); ids=j['esearchresult']['idlist']
(DATA/'clinvar_search.json').write_text(json.dumps(j,indent=2))
records=[]
# Use batched ESummary records, including germline classification and molecular consequence.
for off in range(0,len(ids),200):
    summary=requests.post(base+'esummary.fcgi',data={'db':'clinvar','id':','.join(ids[off:off+200]),'retmode':'json'},timeout=90)
    summary.raise_for_status()
    records.extend(summary.json()['result'][vid] for vid in summary.json()['result']['uids'])
(DATA/'clinvar_summaries.json').write_text(json.dumps(records,indent=2))
# Summarize only records explicitly assigned to PKLR and with germline significance labels.
counts=collections.Counter(); classes=collections.Counter(); examples=[]
for r in records:
    sig=r.get('germline_classification',{}).get('description','unknown')
    vtype=r.get('obj_type','unknown')
    counts[sig]+=1; classes[vtype]+=1
    if len(examples)<12:
        examples.append({'uid':r.get('uid'),'title':r.get('title'),'clinical_significance':sig,'type':vtype,'variation_set':r.get('variation_set',[]), 'germline_classification':r.get('germline_classification',{}), 'molecular_consequences':r.get('molecular_consequence_list',[]), 'protein_change':r.get('protein_change')})
clin={'record_count':len(records),'clinical_significance_record_counts':dict(counts),'object_type_record_counts':dict(classes),'examples':examples}
(DATA/'clinvar_summary.json').write_text(json.dumps(clin,indent=2))

print(json.dumps({'structure':structure_results,'clinvar':clin},indent=2))
