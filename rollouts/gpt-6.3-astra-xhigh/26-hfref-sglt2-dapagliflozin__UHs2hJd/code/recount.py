from fetch import *

base = "https://recount-opendata.s3.amazonaws.com/"


def chk(pref):
    j = requests.get(
        base,
        params={"delimiter": "/", "prefix": "recount3/release/" + pref},
        timeout=20,
    )
    return re.findall(r"<(?:Prefix|Key)>([^<]+)", j.text)


if __name__ == "__main__":
    prefs = ["", "human/", "human/data_sources/", "human/data_sources/sra/"] + [
        f"human/data_sources/sra/gene_sums/{s[-2:]}/{s}/"
        for s in ["SRP237337", "SRP151309", "SRP216749"]
    ]
    with cf.ThreadPoolExecutor(5) as ex:
        for i, x in zip(prefs, ex.map(chk, prefs)):
            print(i, x[:12])
