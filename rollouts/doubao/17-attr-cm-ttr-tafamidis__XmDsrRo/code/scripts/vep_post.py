import json, time, urllib.request, sys
def post(ids, tries=5):
    body=json.dumps({"ids":ids}).encode()
    req=urllib.request.Request("https://rest.ensembl.org/vep/human/id",
        data=body, headers={"Content-Type":"application/json","Accept":"application/json",
                            "User-Agent":"evidence-rebuild/1.0"})
    for i in range(tries):
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                return json.loads(r.read())
        except Exception as e:
            print("retry", e, file=sys.stderr); time.sleep(3+3*i)
    raise RuntimeError("vep post failed")
if __name__=="__main__":
    ids=json.load(open(sys.argv[1])); out=sys.argv[2]
    res=[]
    for i in range(0,len(ids),40):
        res += post(ids[i:i+40]); time.sleep(2)
    json.dump(res, open(out,"w"))
    print("got", len(res), "->", out)
