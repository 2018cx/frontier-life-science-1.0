import pandas as pd, re, json
df = pd.read_csv("data/GLA_clinvar.tsv", sep="\t", dtype=str)
df = df.drop_duplicates(subset=["#AlleleID"]).copy()
print("unique alleles:", len(df))
print("\nClinicalSignificance counts:")
print(df.ClinicalSignificance.value_counts().to_string())
print("\nType counts:")
print(df.Type.value_counts().to_string())

def bucket(s):
    s=str(s)
    if s.startswith("Pathogenic") and "risk" not in s: return "Pathogenic"
    if s.startswith("Likely pathogenic"): return "Likely pathogenic"
    if "risk factor" in s: return "risk factor"
    if s.startswith("Benign"): return "Benign"
    if s.startswith("Likely benign"): return "Likely benign"
    if s.startswith("Uncertain"): return "VUS"
    if s.startswith("Conflicting"): return "Conflicting"
    if "not provided" in s or s=="nan": return "Not provided"
    return "Other"
df["bucket"] = df.ClinicalSignificance.map(bucket)
print("\nBucket counts:")
print(df.bucket.value_counts().to_string())

# parse protein HGVS from Name
def prot(name):
    m = re.search(r"\(p\.(.*?)\)", str(name))
    if not m:
        m = re.search(r"p\.(.*?)$", str(name))
    return m.group(1) if m else None
df["prot"] = df.Name.map(prot)
def consequence(p):
    if p is None: return "no p. annotation"
    if "Ter" in p or "*" in p: return "nonsense/stop"
    if "fs" in p or "delins" in p or "del" in p or "ins" in p or "dup" in p: return "indel/frameshift"
    if "=" in p: return "synonymous"
    m = re.match(r"^([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$", p)
    if m: return "missense"
    if "?" in p: return "uncertain position"
    return "other"
df["consequence"] = df.prot.map(consequence)
print("\nConsequence x bucket (P/LP focus):")
plp = df[df.bucket.isin(["Pathogenic","Likely pathogenic"])]
print(plp.consequence.value_counts().to_string())
print("\nFull crosstab:")
print(pd.crosstab(df.consequence, df.bucket).to_string())
df.to_csv("results/gla_clinvar_annotated.tsv", sep="\t", index=False)
