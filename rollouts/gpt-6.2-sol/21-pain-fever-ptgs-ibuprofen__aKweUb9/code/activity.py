from pathlib import Path
from collections import Counter
import re,openpyxl
w=openpyxl.load_workbook(Path('/app/data/raw/spd-original.xlsx'),read_only=True,data_only=True)
r=w["Sheet1"].values; hd=next(r); print('Original assay column names:',hd[:11]); sdf=Path('/app/data/raw/ibuprofen.sdf').read_text(); key=re.search(r'<PUBCHEM_IUPAC_INCHIKEY>\n([^\n]+)',sdf)[1]; print('PubChem key:',key); ids={}; examples=set(['ibuprofen','celecoxib','rofecoxib','naproxen','acetaminophen','dexibuprofen','diclofenac','caffeine','indomethacin']); counts=Counter()
# Only original measured SPD fields (columns 2, 4–11), no external activity or target annotations.
for row in r:
    name,ikey,aid,grp,assay,qual,val,ns,nt=(row[i] for i in [1,3,4,5,6,7,8,9,10]);
    if not assay or not re.search(r'ptgs[12]',assay,re.I):continue
    counts[(aid,assay,qual)]+=1
    if name in examples:print(name,ikey,aid,grp,assay,qual,val,'curves summarized/total',ns,nt)
    if name=='ibuprofen':
        assert key==ikey
        ids[aid]=(qual,val)
for k,v in sorted(counts.items(),key=lambda k:str(k[0])):print('panel',k,v)
print('Observed ibuprofen assays',ids)
print("Numeric human COX-1/COX-2 lower-bound assay comparisons (apparent, nonmatched):",[(aid,ids[41632][1]/ids[aid][1]) for aid in [41633,3198]])
meta=openpyxl.load_workbook(Path("/app/data/raw/spd-springer.xlsx"),read_only=True,data_only=True)
for row in meta["S Data 3"].values:
    if row[1] in ids:print("Protocol metadata",row[:14])
