#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os, time, csv, io, argparse, logging, urllib.parse
from typing import Dict, Any, List, Set
import requests

EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
EMAIL = os.environ.get("NCBI_EMAIL", "mw1472@georgetown.edu")
API_KEY = os.environ.get("NCBI_API_KEY")

REQS_PER_SEC = 9.0 if API_KEY else 2.5
MIN_INTERVAL = 1.0 / REQS_PER_SEC
_last_call_ts = 0.0

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s | %(levelname)s | %(message)s",
    datefmt="%H:%M:%S"
)

def _sleep():
    global _last_call_ts
    now = time.time()
    dt = now - _last_call_ts
    if dt < MIN_INTERVAL:
        time.sleep(MIN_INTERVAL - dt)
    _last_call_ts = time.time()

def _get(path: str, params: Dict[str, Any], timeout: int = 60, retries: int = 3):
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

            logging.warning(path + " HTTP " + str(r.status_code) + " try " + str(k))

        except requests.RequestException as e:
            logging.warning(path + " error " + str(e) + " try " + str(k))

        time.sleep(k)

    r.raise_for_status()
    return r

def _json_from_response(r, label: str):
    try:
        return r.json()
    except Exception:
        logging.warning("JSON decode failed for " + label)
        logging.warning(r.text[:1000])
        return {}

def esearch(db: str, term: str, retmax: int = 100000) -> List[str]:
    r = _get(
        "esearch.fcgi",
        {
            "db": db,
            "term": term,
            "retmode": "json",
            "retmax": retmax
        }
    )

    j = _json_from_response(r, "esearch " + db)
    return j.get("esearchresult", {}).get("idlist", []) or []

def esummary(db: str, ids: List[str]) -> Dict[str, Any]:
    if not ids:
        return {"uids": []}

    r = _get(
        "esummary.fcgi",
        {
            "db": db,
            "id": ",".join(ids),
            "retmode": "json"
        },
        timeout=120
    )

    j = _json_from_response(r, "esummary " + db)
    return j.get("result", {}) or {"uids": []}

def elink_ids(from_db: str, to_db: str, uid: str) -> List[str]:
    r = _get(
        "elink.fcgi",
        {
            "dbfrom": from_db,
            "db": to_db,
            "id": uid,
            "retmode": "json"
        },
        timeout=120
    )

    j = _json_from_response(r, "elink " + from_db + " to " + to_db + " uid " + uid)

    out = []

    for linkset in j.get("linksets", []) or []:
        for dbs in linkset.get("linksetdbs", []) or []:
            for link in dbs.get("links", []) or []:
                out.append(str(link))

    return sorted(set(out))

def efetch_runinfo_for_sra_uids(uids: List[str]) -> List[Dict[str, str]]:
    rows = []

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

        if not text:
            continue

        if text.startswith("<?xml"):
            logging.warning("SRA runinfo returned XML instead of CSV")
            continue

        reader = csv.DictReader(io.StringIO(text))

        for row in reader:
            rows.append(row)

    return rows

def srrs_from_sra_uids(sra_uids: List[str]) -> List[str]:
    rows = efetch_runinfo_for_sra_uids(sra_uids)
    out: Set[str] = set()

    for r in rows:
        run = (r.get("Run") or "").strip()

        if run.startswith("SRR") or run.startswith("ERR") or run.startswith("DRR"):
            out.add(run)

    return sorted(out)

def biosample_accessions(biosample_uids: List[str]) -> List[str]:
    out = []

    for i in range(0, len(biosample_uids), 200):
        chunk = biosample_uids[i:i + 200]
        summ = esummary("biosample", chunk)

        for uid in summ.get("uids", []) or []:
            rec = summ.get(uid, {}) or {}
            acc = rec.get("accession") or ""

            if acc:
                out.append(acc)

    return sorted(set(out))

def bioproject_accessions(bioproject_uids: List[str]) -> List[str]:
    out = []

    for i in range(0, len(bioproject_uids), 200):
        chunk = bioproject_uids[i:i + 200]
        summ = esummary("bioproject", chunk)

        for uid in summ.get("uids", []) or []:
            rec = summ.get(uid, {}) or {}

            acc = (
                rec.get("project_acc")
                or rec.get("project_accession")
                or rec.get("accession")
                or rec.get("archiveid")
                or ""
            )

            if isinstance(acc, dict):
                acc = acc.get("archive_acc") or acc.get("accession") or ""

            if acc:
                out.append(str(acc))

    return sorted(set(out))

def gather_rows(query: str, retmax: int = 100000, complete_only: bool = False) -> List[Dict[str, str]]:
    nuccore_uids = esearch("nuccore", query, retmax=retmax)
    logging.info("Nucleotide records found: " + str(len(nuccore_uids)))

    rows = []

    for i in range(0, len(nuccore_uids), 100):
        chunk = nuccore_uids[i:i + 100]
        nuccore_sum = esummary("nuccore", chunk)

        for uid in chunk:
            rec = nuccore_sum.get(uid, {}) or {}

            accession = rec.get("accessionversion") or rec.get("caption") or ""
            title = rec.get("title") or ""
            organism = rec.get("organism") or ""
            length = str(rec.get("slen") or rec.get("length") or "")

            if complete_only:
                if "complete genome" not in title.lower():
                    continue

            logging.info("Checking nucleotide " + str(accession))

            biosample_uids = elink_ids("nuccore", "biosample", uid)
            bioproject_uids = elink_ids("nuccore", "bioproject", uid)

            all_sra_uids: Set[str] = set()

            direct_sra_uids = elink_ids("nuccore", "sra", uid)
            for sra_uid in direct_sra_uids:
                all_sra_uids.add(sra_uid)

            for bs_uid in biosample_uids:
                bs_sra_uids = elink_ids("biosample", "sra", bs_uid)
                for sra_uid in bs_sra_uids:
                    all_sra_uids.add(sra_uid)

            srrs = srrs_from_sra_uids(sorted(all_sra_uids))

            if not srrs:
                continue

            biosamples = biosample_accessions(biosample_uids)
            bioprojects = bioproject_accessions(bioproject_uids)

            rows.append({
                "Organism name": organism,
                "Nucleotide": accession,
                "Length": length,
                "Title": title,
                "BioSample": ",".join(biosamples),
                "BioProject": ",".join(bioprojects),
                "SRA": ",".join(srrs),
                "NCBI Nucleotide Link": "https://www.ncbi.nlm.nih.gov/nuccore/" + accession
            })

    return rows

def write_csv(rows: List[Dict[str, str]], out_path: str):
    cols = [
        "Organism name",
        "Nucleotide",
        "Length",
        "Title",
        "BioSample",
        "BioProject",
        "SRA",
        "NCBI Nucleotide Link"
    ]

    with open(out_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)

    logging.info("Wrote " + str(len(rows)) + " rows -> " + out_path)

def main():
    ap = argparse.ArgumentParser(
        description="Only write nucleotide records that have linked SRRs."
    )

    ap.add_argument("--query", required=True)
    ap.add_argument("--retmax", type=int, default=100000)
    ap.add_argument("--out", default="nuccore_srr_linked_only.csv")
    ap.add_argument("--complete-only", action="store_true")

    args = ap.parse_args()

    rows = gather_rows(
        args.query,
        retmax=args.retmax,
        complete_only=args.complete_only
    )

    write_csv(rows, args.out)

if __name__ == "__main__":
    main()