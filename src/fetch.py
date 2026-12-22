#!/usr/bin/env python3
"""Fetch the files named in a manifest. Pacing respects NCBI's guidance
(no more than 3 requests/second); we use one request every 0.7 s."""
import argparse, csv, os, sys, time, urllib.request

# NCBI asks that automated requests identify a contact address. Set
# MELSPAT_CONTACT in the environment; the placeholder below is used if unset,
# and NCBI may throttle requests that carry no real contact.
_CONTACT = os.environ.get("MELSPAT_CONTACT", "set MELSPAT_CONTACT")
UA = f"melanoma-spatial-study/0.1 (academic reanalysis; contact: {_CONTACT})"

def get(url, dest, pause=0.7):
    if os.path.exists(dest) and os.path.getsize(dest) > 0:
        return "skip", os.path.getsize(dest)
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    tmp = dest + ".part"
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=300) as r, open(tmp, "wb") as f:
        n = 0
        while True:
            chunk = r.read(1 << 20)
            if not chunk:
                break
            f.write(chunk); n += len(chunk)
    os.replace(tmp, dest)
    time.sleep(pause)
    return "got", n

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--outdir", required=True)
    A = ap.parse_args()
    with open(A.manifest) as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    print(f"{len(rows)} sections in manifest")
    for row in rows:
        sid = row["section_id"]
        for key, suffix in (("h5_url", "matrix.h5"), ("pos_url", "positions.csv.gz")):
            url = (row.get(key) or "").strip()
            if not url:
                print(f"  {sid}: MISSING {key}"); continue
            dest = os.path.join(A.outdir, sid, suffix)
            try:
                status, n = get(url, dest)
                print(f"  {sid} {suffix}: {status} {n/1e6:.1f} MB")
            except Exception as e:
                print(f"  {sid} {suffix}: FAILED {type(e).__name__} {e}")
