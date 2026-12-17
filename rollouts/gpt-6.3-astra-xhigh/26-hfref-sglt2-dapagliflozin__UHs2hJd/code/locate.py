import requests, concurrent.futures as cf, sys, json, os
from fetch import raw

fields = [
    "accession_id",
    "disease_trait",
    "initial_sample_size",
    "full_summary_stats",
    "full_summary_stats_available",
]


def f(t):
    try:
        url = "https://www.ebi.ac.uk/gwas/rest/api/v2/studies"
        r = requests.get(url, params={"diseaseTrait": t, "size": 200}, timeout=20)
        z = r.json()
        a = [
            {k: s.get(k) for k in fields}
            for s in z["_embedded"]["studies"]
            if s["full_summary_stats_available"]
        ]
        print(
            t,
            z["page"]["totalElements"],
            [(s["accession_id"], s["initial_sample_size"][:80]) for s in a][:25],
            flush=True,
        )
        with open(raw / ("search_" + t.replace(" ", "_") + ".json"), "w") as o:
            json.dump(a, o)
    except Exception as e:
        print(t, str(e))


if __name__ == "__main__":
    with cf.ThreadPoolExecutor(4) as ex:
        list(ex.map(f, sys.argv[1:]))
