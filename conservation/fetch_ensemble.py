#!/usr/bin/env python3
"""
Fetch Ensembl Compara EPO_EXTENDED alignments (fish set) via REST, write CSV.

Usage:
  python fetch_epo_extended.py \
      --species danio_rerio \
      --regions regions.txt \
      --out fish_epo_extended.csv \
      --max_retries 5 --sleep 0.2

Input format for --regions:
  Each line is a region string like:
    1:1000000-1010000
    2:1-500000
    25:10000-25000

Notes:
- Uses Ensembl REST endpoint:
  /alignment/region/{species}/{region}?method=EPO_EXTENDED&species_set_group=fish
- Adds simple retry/backoff for 429/5xx
- Writes one CSV with columns:
  query_species, query_region, species, seq_region, start, end, strand, seq
"""

import argparse
import csv
import sys
import time
from typing import List
import requests

ENSEMBL_BASE = "https://rest.ensembl.org"

def fetch_alignment(species: str, region: str, max_retries: int = 5, sleep_s: float = 0.2):
    """Fetch alignments for a single region with retry logic."""
    url = f"{ENSEMBL_BASE}/alignment/region/{species}/{region}"
    params = {"method": "EPO_EXTENDED", "species_set_group": "fish"}
    headers = {"Content-Type": "application/json"}
    for attempt in range(1, max_retries + 1):
        try:
            r = requests.get(url, params=params, headers=headers, timeout=60)
            # Handle throttling / transient server errors
            if r.status_code in (429, 500, 502, 503, 504):
                wait = min(5.0, sleep_s * attempt * 2)
                time.sleep(wait)
                continue
            r.raise_for_status()
            return r.json()
        except requests.RequestException as e:
            if attempt == max_retries:
                raise
            wait = min(5.0, sleep_s * attempt * 2)
            time.sleep(wait)
    return []

def parse_regions(path: str) -> List[str]:
    regions = []
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            regions.append(s)
    return regions

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--species", required=True, help="Query species (e.g., danio_rerio)")
    ap.add_argument("--regions", required=True, help="Path to file with regions (chr:start-end per line)")
    ap.add_argument("--out", required=True, help="Output CSV path")
    ap.add_argument("--max_retries", type=int, default=5, help="Max retries for REST calls")
    ap.add_argument("--sleep", type=float, default=0.2, help="Base sleep between retries (s)")
    args = ap.parse_args()

    regions = parse_regions(args.regions)
    if not regions:
        print("No regions found in input.", file=sys.stderr)
        sys.exit(1)

    with open(args.out, "w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=[
                "query_species",
                "query_region",
                "species",
                "seq_region",
                "start",
                "end",
                "strand",
                "seq",
            ],
        )
        writer.writeheader()

        for i, region in enumerate(regions, 1):
            try:
                data = fetch_alignment(
                    species=args.species,
                    region=region,
                    max_retries=args.max_retries,
                    sleep_s=args.sleep,
                )
            except Exception as e:
                print(f"[WARN] Failed region {region}: {e}", file=sys.stderr)
                continue

            # The response is typically a list of blocks, each with "alignments"
            # We flatten to row-per-sequence
            for aln in data or []:
                aligns = aln.get("alignments", [])
                for seq in aligns:
                    writer.writerow({
                        "query_species": args.species,
                        "query_region": region,
                        "species": seq.get("species"),
                        "seq_region": seq.get("seq_region"),
                        "start": seq.get("start"),
                        "end": seq.get("end"),
                        "strand": seq.get("strand"),
                        "seq": seq.get("seq"),
                    })

            # Be polite to the API (up to ~15 req/s allowed, but we stay gentler)
            time.sleep(0.1)

if __name__ == "__main__":
    main()
