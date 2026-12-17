from get import *
from pyliftover import LiftOver

urls = json.loads((R / "gwas_urls.json").read_text())
lo = LiftOver(str(R / "chain.gz"))
regions = {
    "PCSK9": (1, 55505221, 55530525),
    "HMGCR": (5, 74632154, 74657929),
    "LDLR": (19, 11200038, 11244492),
    "NPC1L1": (7, 44552134, 44580914),
    "ACLY": (17, 40023161, 40086795),
}


def extra(x):
    gene, t = x
    ch, a, b = regions[gene]
    c = (a + b) // 2
    if t in ["cad", "fin"]:
        c = lo.convert_coordinate("chr" + str(ch), c - 1)[0][1] + 1
    f = R / (gene + t + ".txt.gz")
    print(gene, t, ch, c)
    if not f.exists():
        f.write_bytes(
            gzip.compress(
                b"\n".join(tbi(urls[t], t, ch, c - 160000, c + 160000)) + b"\n"
            )
        )


if __name__ == "__main__":
    jobs(
        extra,
        [(g, t) for g in regions if g != "ACLY" for t in ["ldl", "cad", "fin", "nf"]],
        4,
    )
