"""ClinVar variant retrieval for a gene and parsing of amino-acid change strings.

Raw source: NCBI E-utilities (db=clinvar), esearch -> esummary(JSON). Nothing is taken
from a curated disease-target resource; the rows are the submitted ClinVar records.

Parsing is deliberately conservative: each row records where the classification and
the protein change came from (`class_source`, `pos_source`) so that a mis-parse is
visible instead of silently dropping records.
"""
import json
import re

from Bio.SeqUtils import seq1

from common import RAW, http_get, log, write_table

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
CLASS_MAP = {
    "pathogenic": "P", "likely pathogenic": "LP", "pathogenic/likely pathogenic": "P/LP",
    "benign": "B", "likely benign": "LB", "benign/likely benign": "B/LB",
    "conflicting classifications of pathogenicity": "Conflicting",
    "uncertain significance": "VUS", "not provided": "NP", "drug response": "Other",
    "risk factor": "Other", "association": "Other", "protective": "Other",
    "affects": "Other", "other": "Other", "no classifications from unflagged records": "Other",
}
AA3 = {"Ter": "*", "Sec": "U", "Xaa": "X"}


def three_to_one(t):
    t = t.strip()
    if len(t) == 1 and t.isupper():
        return t
    t = t.capitalize()
    if t in AA3:
        return AA3[t]
    return seq1(t) if re.fullmatch(r"[A-Za-z]{3}", t) else None


def parse_protein_change(text):
    """Return (ref, pos, alt) for strings like 'R403Q', 'Arg403Gln', 'p.(Arg403Gln)', '=' None.

    Returns None when no single missense change can be parsed.
    """
    if not text:
        return None
    s = str(text)
    # normalise upper-case three-letter codes (e.g. 'TER403GLN') so the regex sees 'Ter403Gln'
    s = re.sub(r"(?<![A-Za-z])([A-Z]{3})(?=\d)", lambda m: m.group(1).capitalize(), s)
    s = re.sub(r"(?<=\d)([A-Z]{3})(?![A-Za-z])", lambda m: m.group(1).capitalize(), s)
    m = re.search(r"(?:p\.)?\(?([A-Z][a-z]{2}|[A-Z])(\d+)([A-Z][a-z]{2}|[A-Z]|=|\*)\)?", s)
    if not m:
        return None
    ref = three_to_one(m.group(1))
    pos = int(m.group(2))
    alt = m.group(3)
    alt = "*" if alt == "*" else ("=" if alt == "=" else three_to_one(alt))
    if ref is None or alt is None:
        return None
    return ref, pos, alt


def classify(obj):
    """Extract a normalised classification from a ClinVar esummary record."""
    gc = obj.get("germline_classification") or {}
    desc = (gc.get("description") or "").strip().lower()
    if desc:
        return CLASS_MAP.get(desc, desc.capitalize()), "germline_classification.description"
    for v in obj.get("variation_set", []):
        cs = v.get("clinical_significance") or {}
        for key in ("pathogenicity", "description"):
            d = str(cs.get(key) or "").strip().lower()
            if d:
                return CLASS_MAP.get(d, d.capitalize()), f"variation_set.clinical_significance.{key}"
    return None, None


def protein_change_of(obj):
    for v in obj.get("variation_set", []):
        if v.get("protein_change"):
            return v["protein_change"], "variation_set.protein_change"
    for v in obj.get("variation_set", []):
        name = v.get("variation_name") or ""
        if "p." in name:
            return name, "variation_set.variation_name"
    for s in obj.get("supporting_submissions", []) or []:
        d = (s.get("clinical_significance") or {}).get("description") or ""
        if "p." in d:
            return d, "supporting_submissions.description"
    return None, None


def summarise(idlist, tool, email, batch=500):
    rows = []
    for i in range(0, len(idlist), batch):
        ids = ",".join(idlist[i:i + batch])
        dest = RAW / f"clinvar_{tool}_esummary_{i//batch:03d}.json"
        r = http_get(f"{EUTILS}/esummary.fcgi", dest=dest,
                     data={"db": "clinvar", "id": ids, "retmode": "json", "tool": tool, "email": email})
        res = r.json()["result"]
        for uid in res.get("uids", []):
            obj = res[uid]
            cls, csrc = classify(obj)
            pchange, psrc = protein_change_of(obj)
            parsed = parse_protein_change(pchange)
            rows.append({
                "uid": uid,
                "title": obj.get("title"),
                "classification": cls, "class_source": csrc,
                "protein_change_raw": pchange, "pos_source": psrc,
                "ref": parsed[0] if parsed else None,
                "pos": parsed[1] if parsed else None,
                "alt": parsed[2] if parsed else None,
                "review_status": (obj.get("germline_classification") or {}).get("review_status"),
            })
    return rows


def ref_consistency(rows, sequence):
    """Flag rows whose parsed reference amino acid disagrees with `sequence` at that position."""
    out = []
    for r in rows:
        r = dict(r)
        if r["pos"] and 1 <= r["pos"] <= len(sequence):
            r["ref_matches_sequence"] = sequence[r["pos"] - 1] == r["ref"]
        else:
            r["ref_matches_sequence"] = None
        out.append(r)
    return out


def fetch_clinvar(gene, tool, email):
    terms = {
        "PLP": f'"{gene}"[gene] AND (pathogenic[clinsig] OR "likely pathogenic"[clinsig] OR "pathogenic/likely pathogenic"[clinsig])',
        "BLB": f'"{gene}"[gene] AND (benign[clinsig] OR "likely benign"[clinsig] OR "benign/likely benign"[clinsig])',
    }
    allrows = {}
    for tag, term in terms.items():
        dest = RAW / f"clinvar_{tag}_esearch.json"
        r = http_get(f"{EUTILS}/esearch.fcgi", dest=dest,
                     params={"db": "clinvar", "term": term, "retmode": "json", "retmax": 0, "tool": tool, "email": email})
        n = r.json()["esearchresult"]["count"]
        log(f"ClinVar {tag}: esearch count = {n}")
        r = http_get(f"{EUTILS}/esearch.fcgi", dest=RAW / f"clinvar_{tag}_esearch_ids.json",
                     params={"db": "clinvar", "term": term, "retmode": "json", "retmax": 100000, "tool": tool, "email": email})
        idlist = r.json()["esearchresult"]["idlist"]
        rows = summarise(idlist, tool, email)
        for row in rows:
            row["query"] = tag
        allrows[tag] = rows
        log(f"ClinVar {tag}: retrieved {len(idlist)} records, parsed {len(rows)}, "
            f"with protein position {sum(r['pos'] is not None for r in rows)}")
    return allrows["PLP"] + allrows["BLB"]
