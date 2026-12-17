from fetch import *
import json
from urllib.parse import urlencode
import xml.etree.ElementTree as ET

def cv():
    e='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
    s=json.load(open(get('clinvar_ids.json',e+'esearch.fcgi?db=clinvar&term=PKLR%5Bgene%5D&retmode=json&retmax=5000')))['esearchresult']
    print('ClinVar',s['count'],flush=True)
    for k in range(0,len(s['idlist']),40):
        ids=s['idlist'][k:k+40]; u=e+'efetch.fcgi?db=clinvar&rettype=vcv&retmode=xml&from_esearch=true&id='+','.join(ids)
        xml=get(f'cv{k}.xml',u)
        obs=ET.parse(xml).findall('VariationArchive')
        print(k,len(obs),flush=True)
        assert {x.get('VariationID') for x in obs}==set(ids)
        time.sleep(.5)

def fetchdoc(item):
    name,url=item
    path=get(name,url)
    return name, path.stat().st_size

if __name__=='__main__':
    docs={
        'mitapivat.json':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/mitapivat/property/CanonicalSMILES,IsomericSMILES,InChIKey,MolecularFormula/JSON',
        'pklr.fa':'https://rest.uniprot.org/uniprotkb/search?query=accession:P30613&format=fasta&includeIsoform=true',
        'pkm.fa':'https://rest.uniprot.org/uniprotkb/search?query=accession:P14618&format=fasta&includeIsoform=true',
        'pklr.json':'https://rest.ensembl.org/lookup/symbol/homo_sapiens/PKLR?expand=1;content-type=application/json',
        'gtex.json':'https://gtexportal.org/api/v2/expression/medianTranscriptExpression?gencodeId=ENSG00000143627.17&datasetId=gtex_v8',
        'gtexjunction.json':'https://gtexportal.org/api/v2/expression/medianJunctionExpression?gencodeId=ENSG00000143627.17&datasetId=gtex_v8',
        'trials.json':'https://clinicaltrials.gov/api/v2/studies?query.intr=mitapivat&fields=NCTId,HasResults,Condition,OutcomeMeasureTitle&pageSize=100',
        **{f'{k}.cif':f'https://files.rcsb.org/ligands/download/{k}.cif' for k in ['WV2','A1EU3','A1EVK','A1EVM']},
        **{n+'.json':f'https://clinicaltrials.gov/api/v2/studies/{n}' for n in ['NCT03548220','NCT04770753','NCT02476916','NCT04000165','NCT04770779']},
        **{f'emd_{em}.map.gz':f'https://files.wwpdb.org/pub/emdb/structures/EMD-{em}/map/emd_{em}.map.gz' for em in (65893,65896,65900,65905,65919)}}
    with cf.ThreadPoolExecutor(1) as pool:
        t=pool.submit(cv)
        for line in many(fetchdoc,docs.items(),5): print(line,flush=True)
        t.result()
