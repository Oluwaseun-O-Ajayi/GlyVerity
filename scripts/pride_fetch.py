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
import time
import urllib.request
from pathlib import Path

V3 = "https://www.ebi.ac.uk/pride/ws/archive/v3/projects/{acc}/files?page={page}&pageSize={size}"
V2 = "https://www.ebi.ac.uk/pride/ws/archive/v2/files/byProject?accession={acc}"


def _records(data) -> list[dict]:
    if isinstance(data, dict):
        for key in ("_embedded", "list", "files", "content"):
            if key in data:
                data = data[key]
                if isinstance(data, dict):
                    data = data.get("files", [])
                break
    return data if isinstance(data, list) and (not data or "fileName" in data[0]) else []


def _get(url: str):
    with urllib.request.urlopen(url, timeout=60) as r:
        return json.load(r)


def file_list(acc: str, size: int = 100) -> list[dict]:
    """All file records of a project: v3 page by page until a short or empty page, else v2."""
    out: dict[str, dict] = {}
    try:
        for page in range(200):
            recs = _records(_get(V3.format(acc=acc, page=page, size=size)))
            before = len(out)
            for r in recs:
                out.setdefault(r["fileName"], r)
            if len(recs) < size or len(out) == before:  # last page, or paging not honoured
                break
    except (OSError, ValueError, KeyError, TypeError) as e:
        print(f"v3 file list failed ({e}); trying v2", file=sys.stderr)
    if not out:
        for r in _records(_get(V2.format(acc=acc))):
            out.setdefault(r["fileName"], r)
    if not out:
        raise SystemExit(f"could not get the file list for {acc}")
    print(f"{len(out)} files in {acc}")
    return list(out.values())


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
        if not fetch(url, dst, size):
            return 1
    return 0


def fetch(url: str, dst: Path, size: int, waits=(5, 20, 60)) -> bool:
    """Download to a .part file, retrying over HTTPS and then FTP; keep it only if the size matches."""
    part = dst.with_name(dst.name + ".part")
    urls = [url, url.replace("https://", "ftp://", 1)]
    for attempt in range(len(waits) + 1):
        for u in urls:
            try:
                urllib.request.urlretrieve(u, part)
            except OSError as err:  # URLError and socket errors are OSError
                print(f"  attempt {attempt + 1} via {u.split(':')[0]}: {err}", flush=True)
                continue
            got = part.stat().st_size
            if size == 0 or got == size:
                part.replace(dst)
                print(f"  {got:,d} bytes (size matches PRIDE)")
                return True
            print(f"  {got:,d} bytes, PRIDE lists {size:,d}: SIZE MISMATCH", flush=True)
        if attempt < len(waits):
            time.sleep(waits[attempt])
    part.unlink(missing_ok=True)
    print(f"  gave up on {dst.name}", file=sys.stderr)
    return False


if __name__ == "__main__":
    raise SystemExit(main())
