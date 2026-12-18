from pathlib import Path
import requests, json, time
ROOT=Path('/app')
S=requests.Session(); S.headers['User-Agent']='independent-evidence-analysis/1.0'
def get(url,path,**params):
    p=ROOT/'data/raw'/path
    r=S.get(url,params=params,timeout=90); r.raise_for_status(); p.write_bytes(r.content)
    print(path, len(r.content), r.url, flush=True)
    return r
# Authoritative gene sequence and identity records
get('https://rest.uniprot.org/uniprotkb/P06280.txt','uniprot_P06280.txt')
get('https://rest.uniprot.org/uniprotkb/P06280.fasta','uniprot_P06280.fasta')
get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi','clinvar_gla_search.xml',db='clinvar',term='"GLA"[gene] AND ("pathogenic"[clinsig] OR "likely pathogenic"[clinsig])',retmax='20000',retmode='xml')
import xml.etree.ElementTree as ET
ids=[x.text for x in ET.parse(ROOT/'data/raw/clinvar_gla_search.xml').findall('.//Id')]
print('GLA P/LP ClinVar IDs',len(ids),flush=True)
# Search PDB by protein sequence, not literature or target annotations.
acc='P06280'
seq=''.join((ROOT/'data/raw/uniprot_P06280.fasta').read_text().splitlines()[1:])
query={'query':{'type':'terminal','service':'sequence','parameters':{'evalue_cutoff':1,'identity_cutoff':0.9,'sequence_type':'protein','value':seq}},'return_type':'polymer_entity','request_options':{'paginate':{'start':0,'rows':500}}}
r=S.post('https://search.rcsb.org/rcsbsearch/v2/query',json=query,timeout=90); print(r.status_code,r.text[:1000] if r.status_code!=200 else '',flush=True); r.raise_for_status()
(ROOT/'data/raw/rcsb_gla_sequence_search.json').write_bytes(r.content)
results=r.json().get('result_set',[])
ids=[x['identifier'] for x in results]
print('PDB entities',len(ids),ids,flush=True)
(ROOT/'data/raw/rcsb_gla_entity_ids.json').write_text(json.dumps(ids))
if ids:
    r=get('https://data.rcsb.org/rest/v1/core/entry/'+ids[0].split('_')[0],'tmp.json')
for acc in ['P06280','P06278','P12544','P10599','P07911','P04062','P36808','P10253']:
    try: get('https://rest.uniprot.org/uniprotkb/'+acc+'.fasta','uniprot_'+acc+'.fasta')
    except Exception as e: print('WARNING',acc,e,flush=True)
get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/migalastat/property/MolecularFormula,CanonicalSMILES,IsomericSMILES,InChI,InChIKey/JSON','pubchem_migalastat.json')
get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/migalastat/SDF','pubchem_migalastat.sdf',record_type='3d')
