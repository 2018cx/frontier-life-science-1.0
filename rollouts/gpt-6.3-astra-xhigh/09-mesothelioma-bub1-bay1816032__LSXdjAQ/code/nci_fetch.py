from download import *
import bs4

u = "https://dtp.cancer.gov/dtpstandard/servlet/SubSets"
params = {
    "subsettype": "DOSE",
    "searchtype": "NSC",
    "searchlist": "803409",
    "outputformat": "xml",
    "Submit": "Submit",
}
r = requests.get(u, params=params, timeout=45)
print(r.status_code, r.url, len(r.content), r.text[:550])
Path("raw/NSC803409.xml").write_bytes(r.content)
