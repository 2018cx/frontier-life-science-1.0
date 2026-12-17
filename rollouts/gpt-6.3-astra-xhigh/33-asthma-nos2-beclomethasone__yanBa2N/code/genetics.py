from region import *

cols = "chrom pos ref alt rsid near pg mlogp bg seg af cases controls".split()
cols2 = "trait chrom pos ref alt variant ma_samples maf pe be see typ ac an r2 obj gene_id median_tpm rsid_q".split()
idcols = ["chrom", "pos", "ref", "alt"]


def readgw(u, start=27528000, end=28028000):
    return pd.read_table(region(u, start, end), names=cols)


e = pd.read_table(region(urls[-1]), names=cols2)
e = e[e.trait == "ENSG00000007171"]
assert (e.groupby(idcols)[["pe", "be", "see"]].nunique() <= 1).all().all()
e = e.drop_duplicates(idcols)
print("NOS2 bulk lung", len(e), e.nsmallest(1, "pe").to_string(index=False))
print("Bonferroni", len(e) * e.pe.min())
print("Using GWAS region positive check:")
pc = readgw(urls[0], 39820000, 39920000)
print(len(pc), pc.nsmallest(1, "pg").to_string(index=False))


def bf(b, se, sd):
    r = sd**2 / (sd**2 + se**2)
    return np.sqrt(1 - r) * np.exp(r * (b / se) ** 2 / 2)


def coloc(z, sd_e=0.15, sd_g=0.2):
    a = bf(z.be, z.see, sd_e)
    b = bf(z.bg, z.seg, sd_g)
    p1 = p2 = 1e-4
    for p12 in [1e-6, 1e-5, 1e-4]:
        w = np.array(
            [
                1,
                p1 * a.sum(),
                p2 * b.sum(),
                p1 * p2 * (a.sum() * b.sum() - a @ b),
                p12 * (a @ b),
            ]
        )
        print(
            "priors",
            sd_e,
            sd_g,
            p12,
            "posterior H0 Hexpr Hasthma Hdistinct Hshared",
            np.round(w / sum(w), 5),
        )


for u in urls[:3]:
    g = readgw(u)
    gg = g[g.af.between(0.01, 0.99)]
    print(
        "All/local-min P",
        len(g),
        g.pg.min(),
        "common",
        len(gg),
        gg.pg.min(),
        "common gene body",
        gg.loc[gg.pos.between(27755283, 27800758), "pg"].agg(["size", "min"]).to_dict(),
    )
    z = e.merge(gg, on=idcols, validate="one_to_one")
    print("exact CHR POS REF ALT lung MAF>=1% matches:", len(z))
    lead = z.nsmallest(1, "pe")
    print(
        z.nsmallest(4, "pe")[
            ["rsid_q", "pos", "ref", "alt", "be", "see", "pe", "bg", "seg", "pg", "af"]
        ].to_string(index=False)
    )
    print(
        "odds ratios",
        np.exp(lead.bg.values[0] + np.array([0, -1.96, 1.96]) * lead.seg.values[0]),
    )
    print(
        "top GWAS shared",
        z.nsmallest(1, "pg")[["rsid_q", "pg", "pe"]].to_string(index=False),
    )
    coloc(z)
    save(z, u.split("/")[-1] + "_shared")
    if u == urls[0]:
        coloc(z, 0.25, 0.10)
