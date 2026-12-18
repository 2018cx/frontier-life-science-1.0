#!/usr/bin/env python3
"""Collect raw primary records for PKLR / mitapivat evidence reconstruction."""
import json, time, pathlib, requests
import pandas as pd
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import gzip

OUT = pathlib.Path('/app/data')
OUT.mkdir(exist_ok=True)
UA = 'evidence-analysis/1.0 (contact: local)'
s = requests.Session(); s.headers['User-Agent'] = UA

def get(url, **kw):
    for i in range(4):
        try:
            r = s.get(url, timeout=90, **kw)
            if r.status_code == 200: return r
            print('GET', url, r.status_code)
        except Exception as e: print('GET error', e)
        time.sleep(2**i)
    r.raise_for_status()

# 1. Drug identity and structure
cid = get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/mitapivat/cids/JSON').json()['IdentifierList']['CID'][0]
props = get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/Title,IUPACName,MolecularFormula,MolecularWeight,ConnectivitySMILES,InChIKey/JSON').json()
(OUT/'pubchem_mitapivat.json').write_text(json.dumps({'cid':cid,'properties':props},indent=2))
sdf = get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/SDF?record_type=3d').content
(OUT/'mitapivat_3d.sdf').write_bytes(sdf)

# 2. ClinVar PKLR variants (raw eSummary records; no curated conclusions copied)
term = 'PKLR[gene]'
ids = get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',
          params={'db':'clinvar','term':term,'retmax':1000,'retmode':'json'}).json()['esearchresult']['idlist']
records = {}
for i in range(0,len(ids),100):
    r = s.post('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',
               data={'db':'clinvar','id':','.join(ids[i:i+100]),'retmode':'json'}, timeout=90)
    records.update(r.json()['result']); time.sleep(0.4)
(OUT/'clinvar_pklr_esummary.json').write_text(json.dumps(records))

# 3. gnomAD v4 gene variant counts
q = '''query Gene($symbol: String!) { gene(gene_symbol: $symbol, reference_genome: GRCh38) {
 gene_id symbol chrom start stop variants(dataset: gnomad_r4) {
 variant_id rsids exome { ac an } genome { ac an }
 } } }'''
r = s.post('https://gnomad.broadinstitute.org/api', json={'query':q,'variables':{'symbol':'PKLR'}}, timeout=120)
r.raise_for_status(); (OUT/'gnomad_pklr_v4.json').write_text(json.dumps(r.json()))

# 4. RCSB structures / structures matched by name
qmita={"query":{"type":"terminal","service":"full_text","parameters":{"value":"mitapivat"}},
       "return_type":"entry","request_options":{"return_all_hits":True}}
r = s.post('https://search.rcsb.org/rcsbsearch/v2/query', json=qmita, timeout=60)
r.raise_for_status(); (OUT/'rcsb_mitapivat_entries.json').write_text(json.dumps(r.json()))
pdbids = [x['identifier'] for x in r.json()['result_set']]
for p in ['8XFD','9WDO','9WDQ','9WDR','9WDT']:
    for e in [f'entry/{p}', f'polymer_entity/{p}/1']:
        rr = get(f'https://data.rcsb.org/rest/v1/core/{e}')
        (OUT/f'rcsb_{p}_{e.replace("/","_")}.json').write_text(json.dumps(rr.json()))
    fn = OUT/'pdb'/f'{p}.cif.gz'; fn.parent.mkdir(exist_ok=True)
    fn.write_bytes(get(f'https://files.rcsb.org/download/{p}.cif.gz').content)

# 5. UniProt canonical sequence/features
u = get('https://rest.uniprot.org/uniprotkb/P30613.json')
(OUT/'uniprot_P30613.json').write_text(json.dumps(u.json()))
(OUT/'uniprot_P30613.fasta').write_bytes(get('https://rest.uniprot.org/uniprotkb/P30613.fasta').content)

# 6. ClinVar gene summary + gene-disease mapping
for fn in ['gene_specific_summary.txt','gene_condition_source_id']:
    (OUT/fn).write_bytes(get('https://ftp.ncbi.nlm.nih.gov/pub/clinvar/' + ('tab_delimited/' if fn.endswith('summary.txt') else '') + fn).content)

# 7. PubChem target/assay raw records for PKLR and mitapivat
pklr_aids = get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/target/genesymbol/PKLR/aids/JSON').json()['IdentifierList']['AID']
mita_aids = get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/aids/JSON').json()['InformationList']['Information'][0]['AID']
(OUT/'pubchem_pklr_aids.json').write_text(json.dumps(pklr_aids))
(OUT/'pubchem_mita_aids.json').write_text(json.dumps(mita_aids))
# Get descriptions for intersection + all assays known under PKLR (raw titles/descriptions)
all_descr = {}
for aid in sorted(set(pklr_aids)):
    try:
        rr = get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{aid}/description/JSON')
        all_descr[str(aid)] = rr.json()
    except Exception as e: print('AID description failed', aid, e)
(OUT/'pubchem_pklr_assay_descriptions.json').write_text(json.dumps(all_descr))
# Fetch the raw assay record and concise table only for the direct PKLR–mitapivat intersection.
common = sorted(set(pklr_aids) & set(mita_aids))
for aid in common:
    a = get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{aid}/JSON?cid={cid}')
    (OUT/f'pubchem_assay_{aid}_mitapivat.json').write_text(json.dumps(a.json()))
    c = get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{aid}/concise/JSON?cid={cid}')
    (OUT/f'pubchem_aid_{aid}_concise.json').write_text(json.dumps(c.json()))

# Ligand dictionary component and DRC gnomAD constraint / ClinVar-linked variants.
(OUT/'WV2.cif').write_bytes(get('https://files.rcsb.org/ligands/download/WV2.cif').content)
qcons = """{ gene(gene_symbol:"PKLR", reference_genome:GRCh38) {
 gnomad_constraint { exp_lof obs_lof oe_lof oe_lof_lower oe_lof_upper lof_z pLI
                     exp_mis obs_mis oe_mis mis_z exp_syn obs_syn oe_syn syn_z }
 clinvar_variants { variant_id clinical_significance review_status }
} }"""
rr = s.post('https://gnomad.broadinstitute.org/api', json={'query':qcons}, timeout=120)
rr.raise_for_status(); (OUT/'gnomad_pklr_constraint_clinvar.json').write_text(json.dumps(rr.json()))

# GTEx v8 median expression for the GENCODE version returned by the GTEx reference endpoint.
r = get('https://gtexportal.org/api/v2/reference/gene', params={'geneId':'ENSG00000143627'})
gid = r.json()['data'][0]['gencodeId']
r = get('https://gtexportal.org/api/v2/expression/medianGeneExpression',
        params={'gencodeId':gid,'datasetId':'gtex_v8'})
(OUT/'gtex_gtex_v8_PKLR.json').write_text(json.dumps(r.json()))

print('collected', cid, len(records), len(pklr_aids), len(mita_aids), common)
