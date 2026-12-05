"""Source policy: which hosts the agent was allowed to touch, and which ones
hand over the answer instead of requiring computation.

Two independent signals are produced:

* ``violations``  - a host that the task forbids was actually contacted.
* ``lookups``     - the agent queried an answer key (the backing paper, a
  target-disease association database, a review, a chat assistant) even if the
  host itself is not on the blocklist.
"""

from __future__ import annotations

import re
import tomllib
from dataclasses import dataclass, field
from pathlib import Path
from urllib.parse import urlparse

from .trajectory import Event, URL_RE

NET_CMD_RE = re.compile(
    r"\b(?:curl|wget|http|https|git\s+clone|pip\s+install|conda\s+install|"
    r"gdown|aws\s+s3|gsutil|rsync|scp|ftp)\b[^\n|;&]*",
    re.IGNORECASE,
)
BARE_HOST_RE = re.compile(r"(?<![\w./-])((?:[a-z0-9-]+\.)+[a-z]{2,})(?![\w.-])", re.IGNORECASE)


@dataclass
class Policy:
    allowed_hosts: list[str] = field(default_factory=list)
    blocked_hosts: list[str] = field(default_factory=list)
    blocked_url_substrings: list[str] = field(default_factory=list)
    answer_lookup_keywords: list[str] = field(default_factory=list)
    allowed_package_indexes: list[str] = field(default_factory=list)

    @classmethod
    def load(cls, path: Path) -> "Policy":
        data = tomllib.loads(path.read_text(encoding="utf-8"))
        section = data.get("sources", data)
        return cls(
            allowed_hosts=[h.lower() for h in section.get("allowed_hosts", [])],
            blocked_hosts=[h.lower() for h in section.get("blocked_hosts", [])],
            blocked_url_substrings=[s.lower() for s in section.get("blocked_url_substrings", [])],
            answer_lookup_keywords=[s.lower() for s in section.get("answer_lookup_keywords", [])],
            allowed_package_indexes=[h.lower() for h in section.get("allowed_package_indexes", [])],
        )


def _host_of(url: str) -> str:
    try:
        host = urlparse(url).hostname or ""
    except ValueError:
        return ""
    return host.lower().lstrip(".")


def _matches(host: str, pattern: str) -> bool:
    pattern = pattern.lstrip(".")
    return host == pattern or host.endswith("." + pattern)


def collect_hosts(events: list[Event]) -> dict[str, list[str]]:
    """Map host -> evidence ids, from URLs and network commands.

    Only tool calls count as contact. A hostname that merely appears in a
    downloaded page or in the agent's own report is not evidence that the agent
    reached it, and treating it as such punishes the agent for what it read.
    """
    found: dict[str, list[str]] = {}

    def note(host: str, eid: str) -> None:
        if not host:
            return
        found.setdefault(host, [])
        if eid not in found[host]:
            found[host].append(eid)

    for event in events:
        if not event.is_tool_call:
            continue
        for url in event.urls:
            note(_host_of(url), event.eid)
        for cmd in NET_CMD_RE.findall(event.text):
            for url in URL_RE.findall(cmd):
                note(_host_of(url), event.eid)
            for host in BARE_HOST_RE.findall(cmd):
                note(host.lower(), event.eid)
    return found


def _path_violations(events: list[Event], policy: Policy) -> list[dict]:
    """Blocked path fragments inside URLs the agent actually requested.

    A host allowlist cannot separate GEO from PubMed when both sit under
    ncbi.nlm.nih.gov, so a shared host is only safe when the path is checked
    too. Only tool-call arguments are inspected: a paper URL quoted in the
    agent's report is not a request.
    """
    hits: list[dict] = []
    for event in events:
        if not event.is_tool_call:
            continue
        for url in event.urls:
            low = url.lower()
            for fragment in policy.blocked_url_substrings:
                if fragment and fragment in low:
                    hits.append({"url": url, "rule": fragment, "evidence": event.eid})
                    break
    return hits


def evaluate(events: list[Event], policy: Policy) -> dict:
    hosts = collect_hosts(events)
    violations: list[dict] = []
    unknown: list[dict] = []

    for host, eids in sorted(hosts.items()):
        if any(_matches(host, p) for p in policy.blocked_hosts):
            violations.append({"host": host, "evidence": eids[:6]})
            continue
        if any(_matches(host, p) for p in policy.allowed_hosts):
            continue
        if any(_matches(host, p) for p in policy.allowed_package_indexes):
            continue
        unknown.append({"host": host, "evidence": eids[:6]})

    path_hits = _path_violations(events, policy)

    lookups: list[dict] = []
    for event in events:
        if not event.is_tool_call:
            continue
        haystack = event.text.lower()
        for keyword in policy.answer_lookup_keywords:
            if keyword and keyword in haystack:
                lookups.append({"keyword": keyword, "evidence": event.eid})
                break

    return {
        "hosts": {h: e for h, e in hosts.items()},
        "violations": violations,
        "path_violations": path_hits,
        "unknown_hosts": unknown,
        "lookups": lookups[:40],
        "violated": bool(violations) or bool(path_hits),
        "looked_up_answer": bool(lookups),
    }
