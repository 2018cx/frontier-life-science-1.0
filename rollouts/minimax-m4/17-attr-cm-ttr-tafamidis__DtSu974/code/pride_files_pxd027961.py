import sys,requests,json
sys.path.insert(0,'/app/analysis');import netdns;netdns.enable()
r=requests.get('https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD027961/files',timeout=180);d=r.json();print('n',len(d))
for x in sorted(d,key=lambda z:z.get('fileSizeBytes',0)):
 print(x['fileName'],x.get('fileSizeBytes'),x.get('fileCategory',{}).get('value'),[p.get('value') for p in x.get('publicFileLocations',[]) if p.get('name')=='FTP Protocol'])
