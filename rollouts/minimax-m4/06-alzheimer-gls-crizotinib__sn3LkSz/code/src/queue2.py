import sys, os, time, requests
sys.path.insert(0,'/app/analysis/pylib')
from dl import dl
Q = [
 ("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL570&targ=self&form=text&view=full", "/app/data/raw/GPL570_platform.txt"),
 ("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL5175&targ=self&form=text&view=full", "/app/data/raw/GPL5175_platform.txt"),
 ("https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL24nnn/GPL24170/soft/GPL24170_family.soft.gz", "/app/data/raw/GPL24170_family.soft.gz"),
]
for u,o in Q:
    try:
        dl(u,o)
    except Exception as e:
        print("FAILED", u, repr(e), flush=True)
print("QUEUE2 DONE", flush=True)
