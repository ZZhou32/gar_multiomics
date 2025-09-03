#!/usr/bin/env python3
"""
Copy all files ending with `_peaks.narrowpeaks` from a source tree into a single folder.

How to use:
  1) Set SRC_DIR and DEST_DIR below.
  2) (Optional) Set DRY_RUN = True to preview, False to actually copy.
  3) Run: python collect_narrowpeaks.py
"""

from pathlib import Path
import shutil
import sys

# >>>>>>>>>>>>>>>>>>>>>>>>>>> EDIT THESE <<<<<<<<<<<<<<<<<<<<<<<<<<
SRC_DIR  = "/mnt/research/FishEvoDevoGeno/raw_reads_4_tony/ATAC_bam/MACS2_stringent"      # e.g., "/mnt/research/your_project"
DEST_DIR = "/mnt/research/FishEvoDevoGeno/raw_reads_4_tony/ATAC_peaks/narrowPeaks_stringent"  # e.g., "/mnt/research/your_project/collected_narrowpeaks"
DRY_RUN  = False                  # True = only print actions, False = copy files
# <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
# Match these filename endings (case-insensitive)
# Covers both singular and plural, with or without the "_peaks" prefix.
INCLUDE_PATTERNS = [
    "_peaks.narrowpeak",
    "_peaks.narrowpeaks",
    ".narrowpeak",
    ".narrowpeaks",
]

def unique_dest_path(dest_dir: Path, filename: str, hint: str) -> Path:
    base = Path(filename).stem
    suffix = Path(filename).suffix
    candidate = dest_dir / filename
    if not candidate.exists():
        return candidate
    if hint:
        candidate = dest_dir / f"{base}__{hint}{suffix}"
        if not candidate.exists():
            return candidate
    i = 2
    while True:
        candidate = dest_dir / (f"{base}__{hint}__{i}{suffix}" if hint else f"{base}__{i}{suffix}")
        if not candidate.exists():
            return candidate
        i += 1

def main():
    src = Path(SRC_DIR).resolve()
    dest = Path(DEST_DIR).resolve()

    if not src.exists() or not src.is_dir():
        print(f"Error: source '{src}' does not exist or is not a directory.", file=sys.stderr)
        sys.exit(1)
    dest.mkdir(parents=True, exist_ok=True)

    def in_dest(p: Path) -> bool:
        # Skip anything already under dest (if dest is inside src)
        try:
            return p.resolve().is_relative_to(dest)
        except AttributeError:
            return str(p.resolve()).startswith(str(dest))

    matched = []
    for p in src.rglob("*"):  # RECURSIVE into all subfolders
        if not p.is_file() or in_dest(p):
            continue
        name_lower = p.name.lower()
        if any(name_lower.endswith(sfx) for sfx in INCLUDE_PATTERNS):
            matched.append(p)

    if not matched:
        print("No matching .narrowPeak/.narrowPeaks files were found.")
        return

    copied = 0
    for f in matched:
        hint = f.parent.name
        target = unique_dest_path(dest, f.name, hint)
        if DRY_RUN:
            print(f"[DRY-RUN] Would copy: {f}  ->  {target}")
        else:
            shutil.copy2(f, target)
            print(f"Copied: {f}  ->  {target}")
            copied += 1

    if DRY_RUN:
        print(f"\n[DRY-RUN] {len(matched)} files would be copied to '{dest}'.")
    else:
        print(f"\nDone. {copied} files copied to '{dest}'.")

if __name__ == "__main__":
    main()