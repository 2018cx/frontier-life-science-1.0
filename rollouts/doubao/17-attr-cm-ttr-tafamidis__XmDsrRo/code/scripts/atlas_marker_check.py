import re, csv
xml = open("/app/analysis/data/E-MTAB-5214-configuration.xml").read()
labels = dict(re.findall(r'<assay_group id="(g\d+)" label="([^"]+)"', xml))
with open("/app/analysis/data/E-MTAB-5214-tpms.tsv") as f:
    rdr = csv.reader(f, delimiter="\t")
    header = next(rdr)[2:]
    data = {row[1]: row[2:] for row in rdr if len(row) > 2}
def med(gene, g):
    cell = data[gene][header.index(g)].split(",")
    return float(cell[2])
markers = {"ALB":"liver", "MYH7":"heart(muscle)", "INS":"pancreas", "HBB":"blood",
           "MB":"skeletal/cardiac muscle", "KRT5":"skin", "SFTPB":"lung", "TG":"thyroid",
           "PRL":"pituitary", "ALDOB":"liver2"}
for gene, hint in markers.items():
    if gene not in data: continue
    vals = sorted(((med(gene,g), g, labels.get(g,"?")) for g in header), reverse=True)[:4]
    print(f"{gene:7s} ({hint:20s}) top:", [(g, round(v,1), lab[:22]) for v,g,lab in vals])
# where does TTR rank highest, with configured labels
ttr = sorted(((med("TTR",g), g, labels.get(g,"?")) for g in header), reverse=True)[:8]
print("\nTTR top columns:", [(g, round(v,1), lab) for v,g,lab in ttr])
