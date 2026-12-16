"""Shared helpers: reproducible HTTP fetches with a provenance manifest, logging, paths.

Every download is appended to data/raw/fetch_manifest.jsonl with
time, url, params, HTTP status, bytes and sha256 of the payload.
"""
import datetime as _dt
import hashlib
import json
import os
import pathlib
import sys
import time

import requests

ROOT = pathlib.Path("/app")
RAW = ROOT / "data" / "raw"
TABLES = ROOT / "analysis" / "tables"
LOGS = ROOT / "analysis" / "logs"
MANIFEST = RAW / "fetch_manifest.jsonl"
for d in (RAW, TABLES, LOGS):
    d.mkdir(parents=True, exist_ok=True)


def now():
    return _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def log(msg):
    line = f"[{now()}] {msg}"
    print(line, flush=True)
    with open(LOGS / "analysis.log", "a") as fh:
        fh.write(line + "\n")


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def http_get(url, dest=None, params=None, data=None, headers=None, retries=3,
             timeout=180, sleep=5):
    """GET/POST `url`. Returns the response. If `dest` is given the body is written there.

    Every attempt is recorded in the manifest (including failures), so a report can
    trace each number to a specific retrieved file and its hash.
    """
    last = None
    for attempt in range(1, retries + 1):
        t0 = time.time()
        rec = {"time": now(), "url": url, "params": params, "attempt": attempt}
        try:
            r = requests.get(url, params=params, timeout=timeout, headers=headers) if data is None \
                else requests.post(url, data=data, timeout=timeout, headers=headers)
            body = r.content
            rec.update(status=r.status_code, bytes=len(body), sha256=sha256(body))
            if dest is not None and r.status_code == 200:
                pathlib.Path(dest).write_bytes(body)
                rec["dest"] = str(dest)
            _manifest(rec)
            if r.status_code == 200:
                return r
            last = RuntimeError(f"HTTP {r.status_code} for {url} :: {body[:200]!r}")
        except Exception as e:  # network error
            rec.update(error=f"{type(e).__name__}: {e}")
            _manifest(rec)
            last = e
        log(f"fetch attempt {attempt} failed for {url}: {last}")
        time.sleep(sleep * attempt)
    raise RuntimeError(f"all {retries} attempts failed for {url}: {last}")


def _manifest(rec):
    with open(MANIFEST, "a") as fh:
        fh.write(json.dumps(rec) + "\n")


def write_table(rows, name):
    """Write a list of dicts to analysis/tables/<name>.tsv and return the path."""
    import csv
    path = TABLES / f"{name}.tsv"
    if not rows:
        path.write_text("")
        log(f"WARNING: table {name} has zero rows")
        return path
    cols = []
    for r in rows:
        for k in r:
            if k not in cols:
                cols.append(k)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    log(f"wrote {len(rows)} rows to {path}")
    return path
