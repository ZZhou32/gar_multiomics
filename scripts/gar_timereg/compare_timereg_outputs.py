#!/usr/bin/env python3
"""Compare two TimeReg output directories with module remapping.

This helps distinguish true TF differences from simple module-number swaps.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from itertools import permutations
from pathlib import Path


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output_a", help="First TimeReg output directory")
    parser.add_argument("output_b", help="Second TimeReg output directory")
    parser.add_argument(
        "--top-n",
        type=int,
        default=30,
        help="Compare only the top N TFs from each module TF table",
    )
    return parser.parse_args()


def read_top_tf_set(path: Path, top_n: int) -> set[str]:
    lines = [line for line in path.read_text().splitlines()[1:] if line.strip()]
    return {line.split("\t")[0] for line in lines[:top_n]}


def find_samples(output_dir: Path) -> list[str]:
    names = set()
    for path in output_dir.glob("*_module*_TF.txt"):
        stem = path.name
        sample = stem.split("_module", 1)[0]
        names.add(sample)
    return sorted(names)


def module_sets(output_dir: Path, sample: str, top_n: int) -> dict[int, set[str]]:
    return {
        mod: read_top_tf_set(output_dir / f"{sample}_module{mod}_TF.txt", top_n)
        for mod in (1, 2, 3)
    }


def best_module_map(
    sets_a: dict[int, set[str]], sets_b: dict[int, set[str]]
) -> tuple[dict[int, int], int]:
    best_perm: tuple[int, int, int] | None = None
    best_score = -1
    for perm in permutations((1, 2, 3)):
        score = sum(len(sets_a[m] & sets_b[perm[m - 1]]) for m in (1, 2, 3))
        if score > best_score:
            best_score = score
            best_perm = perm
    assert best_perm is not None
    return {m: best_perm[m - 1] for m in (1, 2, 3)}, best_score


def main() -> int:
    args = parse_args()
    out_a = Path(args.output_a).resolve()
    out_b = Path(args.output_b).resolve()

    samples = sorted(set(find_samples(out_a)) & set(find_samples(out_b)))
    if not samples:
        raise SystemExit("No shared samples found between the two output directories.")

    recurring_only_a: Counter[str] = Counter()
    recurring_only_b: Counter[str] = Counter()
    only_a_hits: defaultdict[str, list[str]] = defaultdict(list)
    only_b_hits: defaultdict[str, list[str]] = defaultdict(list)

    print(f"Comparing {len(samples)} samples with top_n={args.top_n}\n")

    for sample in samples:
        sets_a = module_sets(out_a, sample, args.top_n)
        sets_b = module_sets(out_b, sample, args.top_n)
        mod_map, score = best_module_map(sets_a, sets_b)
        print(f"{sample}\tmodule_map={mod_map}\toverlap_score={score}")

        for mod in (1, 2, 3):
            matched_mod = mod_map[mod]
            only_a = sorted(sets_a[mod] - sets_b[matched_mod])
            only_b = sorted(sets_b[matched_mod] - sets_a[mod])

            if only_a or only_b:
                print(f"  module{mod} vs module{matched_mod}")
                if only_a:
                    print(f"    only_a: {', '.join(only_a)}")
                    for tf in only_a:
                        recurring_only_a[tf] += 1
                        only_a_hits[tf].append(f"{sample}:m{mod}->m{matched_mod}")
                if only_b:
                    print(f"    only_b: {', '.join(only_b)}")
                    for tf in only_b:
                        recurring_only_b[tf] += 1
                        only_b_hits[tf].append(f"{sample}:m{mod}->m{matched_mod}")
        print()

    print("Recurring only_a TFs after remapping:")
    for tf, n in recurring_only_a.most_common():
        hits = ", ".join(only_a_hits[tf])
        print(f"  {tf}\t{n}\t{hits}")

    print("\nRecurring only_b TFs after remapping:")
    for tf, n in recurring_only_b.most_common():
        hits = ", ".join(only_b_hits[tf])
        print(f"  {tf}\t{n}\t{hits}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
