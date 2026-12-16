import sys,urllib.request,gzip,io,time
sys.path.insert(0,'/app/analysis'); import netfetch
url='https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz'
req=urllib.request.Request(url,headers={'User-Agent':'evidence-rebuild/1.0'})
with urllib.request.urlopen(req,timeout=120) as r, gzip.GzipFile(fileobj=r) as gz:
    header=gz.readline().decode().rstrip('\n').split('\t')
    print('columns',len(header),[(i,x) for i,x in enumerate(header) if x in ('GeneSymbol','ClinicalSignificance','PhenotypeList','OriginSimple','ReviewStatus','Name','Type','Assembly','Chromosome','Start','Stop','ReferenceAllele','AlternateAllele')],flush=True)
    ix={x:i for i,x in enumerate(header)}
    out=open('/app/analysis/clinvar_gla.tsv','w')
    out.write('\t'.join(header)+'\n')
    n=0; total=0; t=time.time()
    for line in gz:
        total+=len(line)
        s=line.decode(errors='replace')
        p=s.rstrip('\n').split('\t')
        if len(p)>ix['GeneSymbol'] and p[ix['GeneSymbol']].split(';')[0]=='GLA' or (len(p)>ix['GeneSymbol'] and p[ix['GeneSymbol']]=='GLA'):
            # exact symbol; retain multi-gene records only if GLA is an exact token
            if 'GLA' in p[ix['GeneSymbol']].split(';'):
                out.write(s); n+=1
        if total//500_000_000 != (total-len(line))//500_000_000:
            print('progress lines',n,'decompressed_GB',round(total/1e9,1),flush=True)
    out.close(); print('DONE variants',n,'decompressed_GB',round(total/1e9,2),'sec',round(time.time()-t,1),flush=True)
