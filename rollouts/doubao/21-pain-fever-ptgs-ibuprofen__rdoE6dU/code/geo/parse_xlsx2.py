import zipfile, json, time, csv
import xml.etree.ElementTree as ET

hdr=json.load(open("geo/gse281503_extract.json"))["header"]
# invert: col letter -> header name
want={}
for col,name in hdr.items():
    if name=="Feature ID": want[col]="feature"
    m=None
    if " - Total gene reads" in name: want[col]=name.replace(" - Total gene reads","")+"__counts"
    elif name.endswith(" - RPKM"): want[col]=name.replace(" - RPKM","")+"__rpkm"
    elif name=="EDGE test: Saline_Vehi vs LPS_Vehi, tagwise dispersions - P-value": want[col]="edge_p"
    elif name=="EDGE test: Saline_Vehi vs LPS_Vehi, tagwise dispersions - Fold change": want[col]="edge_fc"
    elif name=="EDGE test: Saline_Vehi vs LPS_Vehi, tagwise dispersions - FDR p-value correction": want[col]="edge_fdr"
cols=sorted(want, key=lambda c:(len(c),c))
print("selected columns:",len(cols))

def col_letters(ref):
    s=""
    for ch in ref:
        if ch.isalpha(): s+=ch
        else: break
    return s

z=zipfile.ZipFile("geo/GSE281503_design.xlsx")
stream=z.open("xl/worksheets/sheet1.xml")
nrow=0; cur=None; t=time.time()
with open("geo/gse281503_per_gene.tsv","w",newline="") as out:
    w=csv.writer(out, delimiter="\t")
    w.writerow(["feature"]+[want[c] for c in cols if want[c]!="feature"])
    for ev, el in ET.iterparse(stream, events=("start","end")):
        tag=el.tag.split("}")[-1]
        if ev=="start" and tag=="row": cur={}
        elif ev=="end" and tag=="c":
            ref=col_letters(el.attrib.get("r",""))
            if ref in want:
                tnode=el.find(".//{*}t"); vnode=el.find(".//{*}v")
                cur[ref]=tnode.text if tnode is not None else (vnode.text if vnode is not None else "")
            el.clear()
        elif ev=="end" and tag=="row":
            nrow+=1
            if nrow>1 and cur:
                w.writerow([cur.get("A","")]+[cur.get(c,"") for c in cols if c!="A"])
            cur=None
            if nrow%10000==0: print("rows",nrow,"elapsed",round(time.time()-t,1),flush=True)
            el.clear()
print("DONE rows:",nrow,"sec:",round(time.time()-t,1))
