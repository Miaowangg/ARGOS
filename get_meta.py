#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
BioSample-centric NCBI extractor.
Each row = ONE (BioSample SAMN, Assembly GCA_...) pair.

Columns:
Organism name | Assembly | Assembly Level | Biosample | SRA | Strain |
Respiratory Disease | Relevant to US? | Link
"""

from __future__ import annotations
import os, time, re, csv, argparse, logging, io
from typing import Dict, Any, List, Optional, Set
import urllib.parse
import requests

EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
EMAIL = os.environ.get("NCBI_EMAIL", "mw1472@georgetown.edu")
API_KEY = os.environ.get("NCBI_API_KEY")

REQS_PER_SEC = 9.0 if API_KEY else 2.5
MIN_INTERVAL = 1.0 / REQS_PER_SEC

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s | %(levelname)s | %(message)s",
    datefmt="%H:%M:%S"
)
_last_call_ts = 0.0

RESP_PATTERNS = re.compile(
    r"(respir|bronch|lung|pulmon|pneumon|sputum|trache|throat|pharyn|nasal|nasophar|sinus)",
    re.IGNORECASE
)
US_PATTERNS = re.compile(r"\b(USA|United States|U\.S\.A\.|U\.S\.)\b", re.IGNORECASE)

def _sleep():
    global _last_call_ts
    now = time.time()
    dt = now - _last_call_ts
    if dt < MIN_INTERVAL:
        time.sleep(MIN_INTERVAL - dt)
    _last_call_ts = time.time()

def _get(path: str, params: Dict[str, Any], timeout: int = 60, retries: int = 3, backoff: float = 0.9) -> requests.Response:
    params = dict(params)
    if EMAIL:
        params.setdefault("email", EMAIL)
    if API_KEY:
        params.setdefault("api_key", API_KEY)

    url = urllib.parse.urljoin(EUTILS_BASE, path)

    for k in range(1, retries + 1):
        _sleep()
        try:
            r = requests.get(url, params=params, timeout=timeout)
            if r.status_code == 200:
                return r
            logging.warning(f"{path} HTTP {r.status_code} try {k}/{retries}")
        except requests.RequestException as e:
            logging.warning(f"{path} error {e} try {k}/{retries}")

        time.sleep(backoff * k)

    r.raise_for_status()
    return r

def esearch(db: str, term: str, retmax: int = 100000) -> List[str]:
    j = _get(
        "esearch.fcgi",
        {"db": db, "term": term, "retmode": "json", "retmax": retmax}
    ).json()
    return j.get("esearchresult", {}).get("idlist", []) or []

def esummary(db: str, ids: List[str]) -> Dict[str, Any]:
    if not ids:
        return {"uids": []}

    return _get(
        "esummary.fcgi",
        {"db": db, "id": ",".join(ids), "retmode": "json"}
    ).json().get("result", {})

def efetch_runinfo_for_sra_uids(uids: List[str]) -> List[Dict[str, str]]:
    rows: List[Dict[str, str]] = []

    for i in range(0, len(uids), 200):
        chunk = uids[i:i + 200]
        r = _get(
            "efetch.fcgi",
            {
                "db": "sra",
                "id": ",".join(chunk),
                "rettype": "runinfo",
                "retmode": "text"
            },
            timeout=120
        )

        text = r.text.strip()
        if not text or text.startswith("<?xml"):
            continue

        reader = csv.DictReader(io.StringIO(text))
        for row in reader:
            rows.append(row)

    return rows

def chunked(seq: List[str], n: int) -> List[List[str]]:
    return [seq[i:i + n] for i in range(0, len(seq), n)]

def _attr(s: Dict[str, Any], keys: List[str]) -> Optional[str]:
    for k in keys:
        v = s.get(k)
        if v:
            return str(v)

    attrs = s.get("attributes")
    if isinstance(attrs, list):
        keyset = {k.lower() for k in keys}
        for a in attrs:
            name = str(a.get("attribute_name") or a.get("name") or "").lower()
            val = a.get("content") or a.get("value") or ""
            if name in keyset and val:
                return str(val)

    return None

def assembly_levels_for_biosample(samn: str) -> Dict[str, str]:
    """
    Return GenBank assembly accessions and their assembly level.

    Example:
        {
            "GCA_000123456.1": "Complete Genome",
            "GCA_000987654.1": "Scaffold",
            "GCA_000555555.1": "Contig"
        }
    """
    ids = esearch("assembly", f"{samn}[BioSample]")
    if not ids:
        return {}

    out: Dict[str, str] = {}

    for ch in chunked(ids, 200):
        summ = esummary("assembly", ch)

        for uid in summ.get("uids", []) or []:
            rec = summ.get(uid, {}) or {}

            acc = (rec.get("assemblyaccession") or "").strip()
            syn = rec.get("synonym") or {}
            ftpgb = (rec.get("ftppath_genbank") or "").strip()
            level = (rec.get("assemblystatus") or "").strip()

            gca = ""

            if acc.startswith("GCA_"):
                gca = acc
            elif isinstance(syn, dict) and str(syn.get("genbank", "")).startswith("GCA_"):
                gca = syn.get("genbank").strip()
            elif ftpgb:
                tail = ftpgb.rstrip("/").split("/")[-1]
                if tail.startswith("GCA_"):
                    gca = tail.split()[0]

            if gca:
                out[gca] = level

    return dict(sorted(out.items()))

def srrs_for_biosample(samn: str) -> List[str]:
    sra_uids = esearch("sra", f"{samn}[BioSample]")

    if not sra_uids:
        return []

    rows = efetch_runinfo_for_sra_uids(sra_uids)
    out: Set[str] = set()

    for r in rows:
        run = (r.get("Run") or "").strip()
        if run.startswith("SRR"):
            out.add(run)

    return sorted(out)

def gather_rows_grouped(query: str, retmax: int = 100000) -> List[Dict[str, str]]:
    bs_uids = esearch("biosample", query, retmax=retmax)
    logging.info(f"BioSamples found: {len(bs_uids)}")

    rows: List[Dict[str, str]] = []

    for bs_batch in chunked(bs_uids, 200):
        bs_sum = esummary("biosample", bs_batch)

        for bs_uid in bs_sum.get("uids", []) or []:
            rec = bs_sum.get(bs_uid, {}) or {}
            samn = (rec.get("accession") or "").strip()

            if not samn:
                continue

            asm_levels = assembly_levels_for_biosample(samn)

            if not asm_levels:
                continue

            srrs = srrs_for_biosample(samn)

            if not srrs:
                continue

            organism = _attr(rec, ["organism_name", "organism"]) or ""
            strain = _attr(rec, ["strain", "strain_name", "isolate", "sample_name"]) or ""
            geo = _attr(rec, ["geo_loc_name", "geographic location"]) or ""

            attrs_text = " ".join([
                str(_attr(rec, ["title"]) or ""),
                str(_attr(rec, ["description"]) or ""),
                str(_attr(rec, ["host"]) or ""),
                str(_attr(rec, ["isolation_source"]) or ""),
                str(_attr(rec, ["tissue"]) or ""),
                str(_attr(rec, ["body_site"]) or ""),
                str(_attr(rec, ["disease"]) or ""),
            ])

            resp = "Yes" if RESP_PATTERNS.search(attrs_text) else "No"
            us = "Yes" if US_PATTERNS.search(geo or "") else "No"
            srr_field = ",".join(srrs)

            for asm, level in asm_levels.items():
                rows.append({
                    "Organism name": organism,
                    "Assembly": asm,
                    "Assembly Level": level,
                    "Biosample": samn,
                    "SRA": srr_field,
                    "Strain": strain,
                    "Respiratory Disease": resp,
                    "Relevant to US?": us,
                    "Link": f"https://www.ncbi.nlm.nih.gov/datasets/genome/{asm}/",
                })

    return rows

def write_csv(rows: List[Dict[str, str]], out_path: str):
    cols = [
        "Organism name",
        "Assembly",
        "Assembly Level",
        "Biosample",
        "SRA",
        "Strain",
        "Respiratory Disease",
        "Relevant to US?",
        "Link"
    ]

    with open(out_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)

    logging.info(f"Wrote {len(rows)} rows → {out_path}")

def main():
    ap = argparse.ArgumentParser(
        description="One row per BioSample and GenBank assembly, with assembly level."
    )
    ap.add_argument(
        "--query",
        required=True,
        help='Example: "Eikenella corrodens[Organism]" or "txid539[Organism:NoExp]"'
    )
    ap.add_argument("--retmax", type=int, default=100000)
    ap.add_argument("--out", default="ncbi_biosample_assembly.csv")

    args = ap.parse_args()

    rows = gather_rows_grouped(args.query, retmax=args.retmax)
    write_csv(rows, args.out)

if __name__ == "__main__":
    main()