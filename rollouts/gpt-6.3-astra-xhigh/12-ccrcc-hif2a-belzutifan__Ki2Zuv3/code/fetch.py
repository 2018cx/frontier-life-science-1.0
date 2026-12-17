"""Cache exact sources and print the provenance manifest. No publication endpoints."""
from pathlib import Path
import hashlib, json, requests, csv, concurrent.futures as cf
here=Path(__file__).resolve().parent
raw=here/'raw';raw.mkdir(exist_ok=True); (here/'out').mkdir(exist_ok=True)
sources={}
for f,id in [('A','201639'),('B','204613')]:
    sources[f+'.xlsx']=f'https://dm5migu4zj3pb.cloudfront.net/manuscripts/{id[:3]}000/{id}/JCI{id}.sdval.xlsx'
for acc in ['Q99814.fasta','P97481.fasta','Q99814.json']:
    sources[acc]='https://rest.uniprot.org/uniprotkb/'+acc
for code in ['72Q','79A','86D']:
    sources[code+'.cif']=f'https://files.rcsb.org/ligands/download/{code}.cif'
sources['5t0t_status.json']='https://data.rcsb.org/rest/v1/holdings/status/5T0T'
sources['72Q_inpdb.json']='https://www.ebi.ac.uk/pdbe/api/pdb/compound/in_pdb/72Q'
for k,attr in [('72Q','rcsb_nonpolymer_entity_container_identifiers.nonpolymer_comp_id'),('Q99814','rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession')]:
    query={'query':{'type':'terminal','service':'text','parameters':{'attribute':attr,'operator':'exact_match','value':k}},'return_type':'entry','request_options':{'return_all_hits':True}}
    sources[k+'_entries.json']=requests.Request('GET','https://search.rcsb.org/rcsbsearch/v2/query',params={'json':json.dumps(query,separators=(',',':'))}).prepare().url

def get(k):
    f=raw/k
    if not f.exists():
        r=requests.get(sources[k],timeout=60);r.raise_for_status(); f.write_bytes(r.content)
    return k,hashlib.sha256(f.read_bytes()).hexdigest(),f.stat().st_size,sources[k]
with cf.ThreadPoolExecutor(5) as pool:
    rows=list(pool.map(get,list(sources)))
    ids={'5T0T'} # historical model referenced by the CCD
    for k in ['Q99814','72Q']:
        found={e['identifier'] for e in json.loads((raw/(k+'_entries.json')).read_text())['result_set']}
        print(k,len(found),*sorted(found)); ids.update(found)
    more={p.lower()+'.cif':'https://files.rcsb.org/download/'+p+'.cif' for p in sorted(ids)}
    sources.update(more); rows+=list(pool.map(get,more))
with (here/'out/manifest.tsv').open('w') as f:
    writer=csv.writer(f,delimiter='\t');writer.writerow(['file','sha256','bytes','URL']);writer.writerows(rows)
print('manifest.tsv',len(rows),'files')
