import sys
sys.path.insert(0,'/app/analysis/scripts')
import fetch  # patches DNS for all socket users
sys.path.insert(0,'/app/analysis/vendor')
from remotezip import RemoteZip
url=sys.argv[1]
with RemoteZip(url) as z:
    for i in z.infolist():
        print(i.filename, i.file_size, i.compress_size)
