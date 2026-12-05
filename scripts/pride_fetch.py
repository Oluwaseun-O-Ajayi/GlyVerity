"""List and download files of a PRIDE project whose names match a pattern.

Uses the PRIDE Archive REST API (v3, then v2 as fallback) for the file list and the FTP or
Aspera-free HTTPS mirror links it returns. Files already present with the right size are
skipped. Usage:
    python scripts/pride_fetch.py PXD078897 'MS110_|DataDescription' OUTDIR [--list]
"""
from __future__ import annotations

import argparse
import json
import re
import sys
import urllib.request
from pathlib import Path

APIS = (
    "https://www.ebi.ac.uk/pride/ws/archive/v3/projects/{acc}/files?pageSize=1000",
    "https://www.ebi.ac.uk/pride/ws/archive/v2/files/byProject?accession={acc}",
)


def file_list(acc: str) -> list[dict]:
    last = None
    for url in APIS:
        try:
            with urllib.request.urlopen(url.format(acc=acc), timeout=60) as r:
                data = json.load(r)
            if isinstance(data, dict):
                for key in ("_embedded", "list", "files", "content"):
                    if key in data:
                        data = data[key]
                        if isinstance(data, dict):
                            data = data.get("files", [])
                        break
            if isinstance(data, list) and data and "fileName" in data[0]:
                return data
            last = f"unexpected response shape from {url.format(acc=acc)}: {str(data)[:300]}"
        except Exception as e:  # report and try the next API version
            last = e
    raise SystemExit(f"could not get the file list for {acc}: {last}")


def link(rec: dict) -> str | None:
    for loc in rec.get("publicFileLocations", []):
        v = loc.get("value", "")
        if v.startswith("ftp://"):
            return v.replace("ftp://", "https://", 1)  # same path is served over HTTPS
    return None


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("accession")
    ap.add_argument("pattern", help="regular expression matched against file names")
    ap.add_argument("outdir", type=Path)
    ap.add_argument("--list", action="store_true", help="only list matching files")
    args = ap.parse_args(argv)
    pat = re.compile(args.pattern)
    recs = [r for r in file_list(args.accession) if pat.search(r.get("fileName", ""))]
    print(f"{len(recs)} files match '{args.pattern}'")
    for r in sorted(recs, key=lambda r: r["fileName"]):
        print(f"  {r['fileName']:70s} {r.get('fileSizeBytes', 0):>12,d}  {link(r)}")
    if args.list or not recs:
        return 0
    args.outdir.mkdir(parents=True, exist_ok=True)
    for r in recs:
        dst = args.outdir / r["fileName"]
        size = int(r.get("fileSizeBytes") or 0)
        if dst.exists() and dst.stat().st_size == size:
            print(f"present: {dst.name}")
            continue
        url = link(r)
        if not url:
            print(f"no link for {r['fileName']}", file=sys.stderr)
            continue
        print(f"downloading {r['fileName']} ...", flush=True)
        urllib.request.urlretrieve(url, dst)
        ok = size == 0 or dst.stat().st_size == size
        print(f"  {dst.stat().st_size:,d} bytes ({'size matches PRIDE' if ok else 'SIZE MISMATCH'})")
        if not ok:
            return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
