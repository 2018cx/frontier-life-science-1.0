import json, os, sys, time
sys.path.insert(0, '/app/analysis')
import net
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
out='/app/data/raw/clinvar_myh7_esummaries.jsonl'
if not os.path.exists(out):
    r=net.get(base+'esearch.fcgi',params={'db':'clinvar','term':'MYH7[gene]','retmode':'json','retmax':10000})
    r.raise_for_status(); ids=r.json()['esearchresult']['idlist']
    print('MYH7 ClinVar UIDs',len(ids))
    with open(out,'w') as f:
        for i in range(0,len(ids),350):
            batch=ids[i:i+350]
            rr=net.get(base+'esummary.fcgi',params={'db':'clinvar','id':','.join(batch),'retmode':'json'},timeout=90)
            rr.raise_for_status(); res=rr.json()['result']
            for uid in batch:
                if uid in res: f.write(json.dumps({'uid':uid,'record':res[uid]},separators=(',',':'))+'\n')
            print('saved',min(i+len(batch),len(ids)),'/',len(ids),flush=True)
            time.sleep(.4)
