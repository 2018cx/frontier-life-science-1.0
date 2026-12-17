from get import *
import gemmi

base = "https://gtexportal.org/api/v2/"


def exp(g):
    j = json.loads(
        get(
            base
            + "reference/gene?geneId="
            + g
            + "&gencodeVersion=v26&genomeBuild=GRCh38%2Fhg38",
            R / (g + ".gene.json"),
        )
    )["data"]
    gene = next(a for a in j if a["geneSymbol"] == g)
    a = json.loads(
        get(
            base
            + "expression/geneExpression?gencodeId="
            + gene["gencodeId"]
            + "&datasetId=gtex_v8",
            R / (g + ".tpm.json"),
        )
    )["data"]
    print(g, len(a), a[0]["unit"], sum(len(x["data"]) for x in a), flush=True)


def pdb(i):
    d = gemmi.cif.read_string(
        gzip.decompress(
            get(
                "https://files.rcsb.org/download/" + i.upper() + ".cif.gz",
                R / (i + ".cif.gz"),
            )
        )
    ).sole_block()
    lig = [
        (r[0], r[1], r[2])
        for r in d.find("_chem_comp.", ["id", "type", "formula"])
        if "non-polymer" in r[1].lower() and r[0] != "HOH"
    ]
    print(i, lig, flush=True)


if __name__ == "__main__":
    genes = "ACLY SLC27A2 SLC27A1 SLC27A5 ACSL1 HMGCR LDLR ALB ACTA1 PCSK9 APOB ACACA".split()
    jobs(exp, genes)
    pdbe = json.loads(
        get(
            "https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/P53396",
            R / "pdbe.json",
        )
    )["P53396"]
    ids = sorted(set(x["pdb_id"] for x in pdbe))
    jobs(pdb, ids)
