import zipfile, json, time
import xml.etree.ElementTree as ET

TARGETS = {"ptgs1","ptgs2","ptges","ptger3","tnf","il1b","il6","nfkb1","actb","gapdh",
           "hprt","tlr4","myd88","trpv1","scn10a","calca","ptgds","ptgis","tbxa2r"}

def col_letters(ref):
    s=""
    for ch in ref:
        if ch.isalpha(): s+=ch
        else: break
    return s

z=zipfile.ZipFile("geo/GSE281503_design.xlsx")
stream=z.open("xl/worksheets/sheet1.xml")
header={}; rows={}; nrow=0; cur=None; t=time.time()
for ev, el in ET.iterparse(stream, events=("start","end")):
    tag=el.tag.split("}")[-1]
    if ev=="start" and tag=="row":
        cur={}
    elif ev=="end" and tag=="c":
        ref=col_letters(el.attrib.get("r",""))
        tnode=el.find(".//{*}t"); vnode=el.find(".//{*}v")
        val=tnode.text if tnode is not None else (vnode.text if vnode is not None else None)
        if cur is not None: cur[ref]=val
        el.clear()
    elif ev=="end" and tag=="row":
        nrow+=1
        if nrow==1:
            header=cur
        else:
            a=(cur or {}).get("A")
            if a and a.lower() in TARGETS: rows[a]=cur
        cur=None
        if nrow % 10000 == 0: print("rows", nrow, "elapsed", round(time.time()-t,1), flush=True)
        el.clear()
print("TOTAL ROWS:", nrow, "sec:", round(time.time()-t,1))
json.dump({"header":header,"rows":rows}, open("geo/gse281503_extract.json","w"), indent=1)
print("n header cols:", len(header), "| targets found:", sorted(rows))
