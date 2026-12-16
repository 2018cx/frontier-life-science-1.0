import sys,requests,os
sys.path.insert(0,'/app/analysis');import netdns;netdns.enable()
u='http://ftp.pride.ebi.ac.uk/pride/data/archive/2022/12/PXD027961/PXD027961_community_annotated.sdrf.tsv';r=requests.get(u,timeout=180);print(r.status_code,len(r.content));open('/app/data/raw/pride/PXD027961/PXD027961_community_annotated.sdrf.tsv','wb').write(r.content)
