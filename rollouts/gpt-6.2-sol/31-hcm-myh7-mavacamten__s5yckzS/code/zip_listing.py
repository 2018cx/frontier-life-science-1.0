from remotezip import RemoteZip
from collections import Counter
from pathlib import Path
import requests
D=Path('/app/data/raw')
URL='https://zenodo.org/records/15389034/files/data_acute_drug_treatment.zip?download=1'
if __name__=='__main__':
 with RemoteZip(URL,timeout=30,initial_buffer_size=256*1024) as z:
  n=z.infolist(); print(len(n),Counter(x.filename.split('/')[0] for x in n));print([(x.filename,x.file_size) for x in n[:60]]);print(Counter(x.filename.rsplit('.',1)[-1] for x in n).most_common(15)); (D/'acute_zip_index.tsv').write_text(''.join(f'{x.filename}\t{x.file_size}\n' for x in n))
