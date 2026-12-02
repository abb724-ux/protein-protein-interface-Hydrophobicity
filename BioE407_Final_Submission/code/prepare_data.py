"""Build the data/ directory from public sources (requires network access).

Not called by runProject.py: the repository ships the files this script writes,
so the analysis runs offline. Re-running it refreshes RCSB metadata and fills
in any missing structure files; existing files are kept.

Usage (from the repository root):  python code/prepare_data.py
"""

import datetime
import gzip
import json
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor

import pandas as pd

from paths import MANIFESTS, METADATA, RCSB_ENTRIES, SKEMPI_CSV, STRUCTURES

SKEMPI_URL = "https://life.bsc.es/pid/skempi2/database/download/skempi_v2.csv"
GRAPHQL_URL = "https://data.rcsb.org/graphql"
FILE_URL = "https://files.rcsb.org/download/{name}.gz"
HOLDINGS_URL = "https://data.rcsb.org/rest/v1/holdings/{kind}/{code}"


def _get(url, data=None, timeout=60, retries=3):
    for attempt in range(retries):
        try:
            req = urllib.request.Request(
                url, data=data, headers={"Content-Type": "application/json"} if data else {}
            )
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except Exception:
            if attempt == retries - 1:
                raise
            time.sleep(2 * (attempt + 1))


def required_codes():
    """PDB codes needed by the three dataset layers, with requested assemblies."""
    jt = pd.read_csv(MANIFESTS / "jt_manifest.csv", dtype=str).fillna("")
    bt = pd.read_csv(MANIFESTS / "bt_manifest.csv", dtype=str)
    skempi = pd.read_csv(SKEMPI_CSV, sep=";", dtype=str)
    files = {(c.lower(), None) for c in jt.pdb_used}
    files |= {(c.lower(), int(a)) for c, a in zip(jt.pdb_used, jt.assembly) if a}
    files |= {(c.lower(), None) for c in bt.bt_pdb}
    files |= {(c[:4].lower(), None) for c in bt.skempi_pdb}
    files.add(("1brs", None))
    single_ala = skempi[
        ~skempi["Mutation(s)_PDB"].str.contains(",")
        & (skempi["Mutation(s)_PDB"].str[-1] == "A")
        & (skempi["Mutation(s)_PDB"].str[0] != "A")
    ]
    files |= {(c[:4].lower(), None) for c in single_ala["#Pdb"]}
    return files


def fetch_metadata(codes):
    query = (
        "query($ids:[String!]!){entries(entry_ids:$ids){rcsb_id exptl{method} "
        "rcsb_entry_info{resolution_combined} struct{title}}}"
    )
    rows = {}
    codes = sorted({c.upper() for c in codes})
    for i in range(0, len(codes), 100):
        payload = json.dumps({"query": query, "variables": {"ids": codes[i : i + 100]}}).encode()
        for e in json.loads(_get(GRAPHQL_URL, data=payload))["data"]["entries"]:
            res = (e.get("rcsb_entry_info") or {}).get("resolution_combined")
            rows[e["rcsb_id"]] = {
                "pdb": e["rcsb_id"],
                "status": "CURRENT",
                "method": ";".join(x["method"] for x in e.get("exptl") or []),
                "resolution": res[0] if res else None,
                "title": (e.get("struct") or {}).get("title"),
                "replaced_by": "",
            }
    for code in codes:
        if code in rows:
            continue
        status = json.loads(_get(HOLDINGS_URL.format(kind="status", code=code)))
        status = status["rcsb_repository_holdings_combined"]["status"]
        repl = ""
        if status == "REMOVED":
            rem = json.loads(_get(HOLDINGS_URL.format(kind="removed", code=code)))
            repl = ";".join(rem.get("rcsb_repository_holdings_removed", {}).get("id_codes_replaced_by") or [])
        rows[code] = {
            "pdb": code,
            "status": status,
            "method": "",
            "resolution": None,
            "title": "",
            "replaced_by": repl,
        }
    df = pd.DataFrame(rows.values()).sort_values("pdb")
    df["retrieved"] = datetime.date.today().isoformat()
    return df


def download(item):
    code, assembly = item
    name = f"{code}.cif" if assembly is None else f"{code}-assembly{assembly}.cif"
    target = STRUCTURES / f"{name}.gz"
    if target.exists():
        return name, "cached"
    data = _get(FILE_URL.format(name=name))
    gzip.decompress(data)
    target.write_bytes(data)
    return name, "downloaded"


def main():
    STRUCTURES.mkdir(parents=True, exist_ok=True)
    METADATA.mkdir(parents=True, exist_ok=True)
    if not SKEMPI_CSV.exists():
        SKEMPI_CSV.parent.mkdir(parents=True, exist_ok=True)
        SKEMPI_CSV.write_bytes(_get(SKEMPI_URL))
    files = required_codes()
    meta = fetch_metadata({c for c, _ in files})
    meta.to_csv(RCSB_ENTRIES, index=False)
    current = set(meta.loc[meta.status == "CURRENT", "pdb"].str.lower())
    todo = sorted(((c, a) for c, a in files if c in current), key=lambda x: (x[0], x[1] or 0))
    with ThreadPoolExecutor(max_workers=6) as pool:
        results = list(pool.map(download, todo))
    n_new = sum(r[1] == "downloaded" for r in results)
    print(
        f"{len(meta)} entries in metadata ({(meta.status != 'CURRENT').sum()} not current); "
        f"{len(results)} structure files ({n_new} downloaded)"
    )


if __name__ == "__main__":
    sys.exit(main())
