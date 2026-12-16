import sys,hashlib,json,time,os
sys.path.insert(0,'/app/analysis/scripts')
import fetch
sys.path.insert(0,'/app/analysis/vendor')
from remotezip import RemoteZip
url=sys.argv[1]; outdir=sys.argv[2]; members=sys.argv[3:]
os.makedirs(outdir,exist_ok=True)
with RemoteZip(url) as z:
    for member in members:
        data=z.read(member)
        out=os.path.join(outdir,os.path.basename(member))
        open(out,'wb').write(data)
        rec={'url':url,'zip_member':member,'output':os.path.abspath(out),'bytes':len(data),'sha256':hashlib.sha256(data).hexdigest(),'downloaded_utc':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),'method':'HTTP range reads of ZIP central directory/member'}
        print(json.dumps(rec,sort_keys=True))
        open('/app/analysis/logs/download_manifest.jsonl','a').write(json.dumps(rec,sort_keys=True)+'\n')
