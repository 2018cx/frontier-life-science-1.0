from common import *

for aid in [743075, 743036, 743066]:
    u = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{aid}/"
    s = get(u + "description/JSON").json()["PC_AssayContainer"][0]["assay"]["descr"]
    print(aid, s["name"], s["protocol"][:3])
    (raw / f"{aid}protocol.txt").write_text("\n".join(s["protocol"]))
    text = get(u + "CSV?cid=20469,21700,5743,5757,6013,5991,5819,2519").text
    z = []
    for row in list(csv.DictReader(io.StringIO(text)))[5:]:
        for k, v in row.items():
            m = re.fullmatch(r"(.*)Activity at ([.\d]+) uM-Replicate_(\d+)", k, re.I)
            if m and v:
                z.append(
                    [
                        row["PUBCHEM_CID"],
                        row["PUBCHEM_SID"],
                        m[1],
                        float(m[2]) * 1000,
                        int(m[3]),
                        float(v),
                    ]
                )
    d = pd.DataFrame(z, columns=["cid", "sid", "type", "nM", "rep", "signal"])
    d.to_csv(raw / f"AID{aid}.csv", index=False)
    print(d.type.unique())
    print(
        d[
            (d.nM < 1000)
            & (d.type.str.contains("Ratio") | (~d.type.str.startswith("W")))
        ]
        .groupby(["cid", "type"])
        .signal.agg(["count", "min", "max"])
        .round(2)
    )
