# bibliographic index for publisher image identifiers only; never request article text or abstracts
from common import *
def find(q):
 p={'query.title':q,'select':'DOI,alternative-id,published,container-title','rows':25,'filter':'type:journal-article'}
 fname='index_'+q.replace(' ','_')+'.json'
 j=json.loads(get('https://api.crossref.org/works',fname,p));return (q,[(a['DOI'],a.get('alternative-id',[])[:1]) for a in j['message']['items'][:18]])
if __name__=='__main__':pool(find,sys.argv[1:],3)
