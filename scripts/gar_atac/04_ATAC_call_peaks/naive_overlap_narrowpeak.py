#!/usr/bin/env python3
"""
naive_overlap_narrowpeak_atleast2.py

ENCODE-style "naive overlap" replicate support filter for narrowPeak.

Logic:
  Given pooled peaks (A) and replicate peak sets (B_i):
    For each replicate i:
      Identify A-peaks supported by replicate i if
        overlap_len / len(A) >= 0.5   OR   overlap_len / len(B_i) >= 0.5
      (implemented as bedtools intersect -u with -f 0.5 and -F 0.5, unioned)
    Count, for each A-peak, how many replicates support it.
    Keep A-peaks with support_count >= REQUIRED, where:
      REQUIRED = 2 if n_reps >= 2 else 1
      (so for 2 reps: require both; for 3 reps: require any 2 of 3)

  Optionally subtract a blacklist BED with bedtools intersect -v.

Requirements:
  - bedtools in PATH
  - Python 3.8+

Usage:
  python naive_overlap_narrowpeak_atleast2.py \
    --pooled pooled_peaks.narrowPeak \
    --reps rep1.narrowPeak rep2.narrowPeak [rep3.narrowPeak] \
    --out label_replicated_naive.narrowPeak \
    [--blacklist gar.blacklist.bed] [--nonamecheck]
"""

import argparse
import gzip
import os
import shutil
import subprocess
import sys
import tempfile
from typing import Iterable, List, Dict


def run(cmd: List[str], **popen_kwargs) -> subprocess.CompletedProcess:
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, **popen_kwargs)
    if p.returncode != 0:
        sys.stderr.write(f"[ERROR] Command failed: {' '.join(cmd)}\n{p.stderr}\n")
        sys.exit(p.returncode)
    return p


def is_gz(path: str) -> bool:
    return path.endswith(".gz")


def gunzip_to_tmp(path: str, tmpdir: str) -> str:
    out = os.path.join(tmpdir, os.path.basename(path).rstrip(".gz"))
    with (gzip.open(path, "rt") if is_gz(path) else open(path, "rt")) as inp, open(out, "wt") as outp:
        shutil.copyfileobj(inp, outp)
    return out


def write_lines(path: str, lines: Iterable[str]) -> None:
    with open(path, "wt") as out:
        for ln in lines:
            out.write(ln)


def parse_args():
    ap = argparse.ArgumentParser(description="Naive overlap support filter for narrowPeak (keep if supported by >=2 reps when nreps>=2).")
    ap.add_argument("--pooled", required=True, help="Pooled peaks (narrowPeak; .gz OK).")
    ap.add_argument("--reps", nargs="+", required=True, help="Replicate peak files (narrowPeak; .gz OK).")
    ap.add_argument("--out", required=True, help="Output narrowPeak (uncompressed).")
    ap.add_argument("--blacklist", default="", help="Optional blacklist BED to subtract.")
    ap.add_argument("--nonamecheck", action="store_true", help="Pass -nonamecheck to bedtools intersect.")
    return ap.parse_args()


def check_nonempty(path: str, label: str) -> None:
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        sys.stderr.write(f"[FATAL] {label} does not exist or is empty: {path}\n")
        sys.exit(2)


def supported_A_lines(a_path: str, b_path: str, nonamecheck: bool) -> List[str]:
    """
    Return unique A lines supported by B under:
      overlap >= 50% of A  OR  overlap >= 50% of B
    Implemented by union of:
      bedtools intersect -u -f 0.50 -a A -b B
      bedtools intersect -u -F 0.50 -a A -b B
    """
    kept: Dict[str, bool] = {}

    base = ["bedtools", "intersect"]
    if nonamecheck:
        base.append("-nonamecheck")

    # Condition 1: >=50% of A covered
    cmd1 = base + ["-u", "-f", "0.50", "-a", a_path, "-b", b_path]
    p1 = run(cmd1)
    for ln in p1.stdout.splitlines():
        kept[ln] = True

    # Condition 2: >=50% of B covered
    cmd2 = base + ["-u", "-F", "0.50", "-a", a_path, "-b", b_path]
    p2 = run(cmd2)
    for ln in p2.stdout.splitlines():
        kept[ln] = True

    return list(kept.keys())


def main():
    args = parse_args()

    # Validate inputs
    check_nonempty(args.pooled, "Pooled peak input")
    for r in args.reps:
        check_nonempty(r, "Replicate peak input")

    nreps = len(args.reps)
    required = 2 if nreps >= 2 else 1
    if nreps > 3:
        sys.stderr.write(f"[WARN] You provided {nreps} replicates. This script will require >=2 by default; adjust if needed.\n")
    sys.stderr.write(f"[INFO] Replicates: {nreps}; required support: >= {required}\n")

    with tempfile.TemporaryDirectory(prefix="naive_overlap_") as tmpd:
        # Use uncompressed copies for bedtools robustness
        pooled_u = gunzip_to_tmp(args.pooled, tmpd) if is_gz(args.pooled) else args.pooled

        # Read pooled lines once (preserve original order)
        with open(pooled_u, "rt") as f:
            pooled_lines = [ln.rstrip("\n") for ln in f if ln.strip()]

        if not pooled_lines:
            open(args.out, "wt").close()
            sys.stderr.write(f"[INFO] Pooled peaks are empty after reading. Wrote empty file: {args.out}\n")
            return

        # Count replicate supports per pooled line (keyed by full line)
        support_count: Dict[str, int] = {ln: 0 for ln in pooled_lines}

        # We need a file for bedtools -a
        pooled_tmp = os.path.join(tmpd, "pooled_A.narrowPeak")
        write_lines(pooled_tmp, (ln + "\n" for ln in pooled_lines))

        for i, rep in enumerate(args.reps, 1):
            rep_u = gunzip_to_tmp(rep, tmpd) if is_gz(rep) else rep
            sup = supported_A_lines(pooled_tmp, rep_u, args.nonamecheck)
            for ln in sup:
                # Only increment if it was in pooled (should be, but be safe)
                if ln in support_count:
                    support_count[ln] += 1
            sys.stderr.write(f"[INFO] Replicate {i}: supported {len(sup)} pooled peaks\n")

        kept_lines = [ln for ln in pooled_lines if support_count.get(ln, 0) >= required]
        sys.stderr.write(f"[INFO] After support filter (>= {required} reps): kept {len(kept_lines)} / {len(pooled_lines)} pooled peaks\n")

        if not kept_lines:
            open(args.out, "wt").close()
            sys.stderr.write(f"[INFO] No peaks remain after replicate support filtering. Wrote empty file: {args.out}\n")
            return

        kept_tmp = os.path.join(tmpd, "kept_supported.narrowPeak")
        write_lines(kept_tmp, (ln + "\n" for ln in kept_lines))

        # Optional blacklist subtraction
        if args.blacklist and os.path.exists(args.blacklist) and os.path.getsize(args.blacklist) > 0:
            out_tmp = os.path.join(tmpd, "bfilt.narrowPeak")
            cmd = ["bedtools", "intersect", "-v", "-a", kept_tmp, "-b", args.blacklist]
            res = run(cmd)
            write_lines(out_tmp, (ln + "\n" for ln in res.stdout.splitlines()))
            shutil.copyfile(out_tmp, args.out)
            sys.stderr.write(f"[INFO] Blacklist-filtered peaks written to: {args.out}\n")
        else:
            shutil.copyfile(kept_tmp, args.out)
            sys.stderr.write(f"[INFO] Peaks written to: {args.out}\n")


if __name__ == "__main__":
    main()
