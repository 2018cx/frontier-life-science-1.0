import json, subprocess, pathlib
x=json.load(open('/app/data/drug/pubchem_90241742_aids.json'))
aids=x['InformationList']['Information'][0]['AID']
out=pathlib.Path('/app/data/drug/aid_descriptions'); out.mkdir(exist_ok=True)
for i in range(0,len(aids),40):
    batch=aids[i:i+40]
    dest=out/f'aids_{batch[0]}_{batch[-1]}.json'
    url='https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/'+','.join(map(str,batch))+'/description/JSON'
    cmd=['curl','-sS','-m','120','--retry','3','--doh-url','https://1.1.1.1/dns-query',url,'-o',str(dest)]
    subprocess.run(cmd,check=True)
    print(dest.name, len(batch), dest.stat().st_size)
