#!/usr/bin/env python3
"""Run to run variation of the authored gene lists (M2).

Reads summary.json from every run directory in one cohort and writes:

  genes_per_state.csv  number of genes each run wrote for each state
  jaccard.csv          gene overlap (Jaccard) for every pair of runs, per state
  recurrence.csv       for each state and gene, how many runs named it
  module_overlap.csv   only with --module-map: overlap of shared module names

    python compare_runs.py ~/nbp_runs/cd8_toy_nb_claude_opus_5_5_high

The module map is a small CSV you write by hand after reading the runs,
with columns run,module,shared_name, so that differently named modules
for the same program (e.g. "exhaustion" and "T_cell_exhaustion") count
as the same.
"""

import argparse
import csv
import json
from itertools import combinations
from pathlib import Path


def jaccard(a: set, b: set) -> float:
    return len(a & b) / len(a | b) if a | b else 1.0


def load_runs(cohort: Path) -> dict[str, dict]:
    runs = {}
    for path in sorted(cohort.glob("*/summary.json")):
        summary = json.loads(path.read_text())
        if summary.get("passed"):
            runs[path.parent.name] = summary
        else:
            print(f"skipping {path.parent.name}: checks did not pass")
    return runs


def write_csv(path: Path, header: list[str], rows: list[list]) -> None:
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


def compare(runs: dict[str, dict], out_dir: Path, module_map: dict | None = None) -> dict:
    states = sorted({s for r in runs.values() for s in r["genes_per_state"]})
    genes = {name: {s: set(r["genes_per_state"].get(s, [])) for s in states}
             for name, r in runs.items()}

    write_csv(out_dir / "genes_per_state.csv", ["run", "state", "n_genes"],
              [[run, s, len(genes[run][s])] for run in runs for s in states])

    pairs = []
    for a, b in combinations(sorted(runs), 2):
        for s in states:
            pairs.append([a, b, s, round(jaccard(genes[a][s], genes[b][s]), 4)])
    write_csv(out_dir / "jaccard.csv", ["run_a", "run_b", "state", "jaccard"], pairs)

    rec = []
    for s in states:
        counts = {}
        for run in runs:
            for g in genes[run][s]:
                counts[g] = counts.get(g, 0) + 1
        rec += [[s, g, n, len(runs)] for g, n in sorted(counts.items(), key=lambda x: (-x[1], x[0]))]
    write_csv(out_dir / "recurrence.csv", ["state", "gene", "n_runs", "of_runs"], rec)

    mean_jaccard = {s: round(sum(p[3] for p in pairs if p[2] == s) /
                             max(1, sum(1 for p in pairs if p[2] == s)), 4)
                    for s in states}

    if module_map is not None:
        shared = {name: {s: {module_map.get((name, m), m)
                             for m, spec in r["modules"].items() if s in spec["states"]}
                         for s in states}
                  for name, r in runs.items()}
        mod_pairs = [[a, b, s, round(jaccard(shared[a][s], shared[b][s]), 4)]
                     for a, b in combinations(sorted(runs), 2) for s in states]
        write_csv(out_dir / "module_overlap.csv", ["run_a", "run_b", "state", "jaccard"], mod_pairs)

    return mean_jaccard


def read_module_map(path: Path) -> dict:
    with open(path) as f:
        return {(row["run"], row["module"]): row["shared_name"] for row in csv.DictReader(f)}


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("cohort", type=Path, help="Directory holding the run directories.")
    p.add_argument("--module-map", type=Path, default=None)
    p.add_argument("--out", type=Path, default=None, help="Default: the cohort directory.")
    args = p.parse_args()

    runs = load_runs(args.cohort)
    if len(runs) < 2:
        p.error(f"need at least 2 passing runs, found {len(runs)}")
    out = args.out or args.cohort
    out.mkdir(parents=True, exist_ok=True)
    mm = read_module_map(args.module_map) if args.module_map else None
    mean = compare(runs, out, mm)
    print(f"{len(runs)} runs compared; mean gene Jaccard per state:")
    for s, v in mean.items():
        print(f"  {s}: {v}")
    print(f"CSVs written to {out}")


if __name__ == "__main__":
    main()
