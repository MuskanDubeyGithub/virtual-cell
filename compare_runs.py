#!/usr/bin/env python3
"""Run to run variation of the authored gene lists (M2).

Reads summary.json from every run directory in one cohort and writes:

  genes_per_state.csv  number of genes each run wrote for each state
  jaccard.csv          gene overlap (Jaccard) for every pair of runs, per state
  recurrence.csv       for each state and gene, how many runs named it
  module_matches.csv   for each module, the closest module in every other run
  module_programmes.csv modules grouped across runs by the genes they share

    python compare_runs.py ~/nbp_runs/cd8_toy_nb_claude_opus_5_5_high

Modules are matched by the genes they hold, not by their names: runs name
the same programme differently ("tissue_residency", "tumour_residency",
"tissue_residency_activation"), so a name is a label here, not a key. Two
modules count as the same programme when their gene overlap (Jaccard) is at
least --module-threshold, which is set before looking at the runs.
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


def modules_of(run: dict, state: str) -> dict[str, set[str]]:
    """The modules that apply to one state, as name -> genes."""
    return {name: set(spec["genes"]) for name, spec in run.get("modules", {}).items()
            if state in spec.get("states", []) and spec.get("genes")}


def match_modules(runs: dict[str, dict], state: str, threshold: float) -> tuple[list, list]:
    """Pair up modules across runs by gene overlap, then group them into programmes."""
    per_run = {name: modules_of(run, state) for name, run in runs.items()}

    matches = []
    for a, b in combinations(sorted(runs), 2):
        for module, genes in sorted(per_run[a].items()):
            best, score = "", 0.0
            for other, other_genes in per_run[b].items():
                overlap = jaccard(genes, other_genes)
                if overlap > score:
                    best, score = other, overlap
            matches.append([a, b, state, module, best, round(score, 4),
                            "same programme" if score >= threshold else "no match"])

    # group modules into programmes: two modules join the same group when they
    # overlap enough, following the chain (single linkage)
    nodes = [(run, name, genes) for run, mods in per_run.items() for name, genes in mods.items()]
    parent = list(range(len(nodes)))

    def root(i: int) -> int:
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i, j in combinations(range(len(nodes)), 2):
        if nodes[i][0] != nodes[j][0] and jaccard(nodes[i][2], nodes[j][2]) >= threshold:
            parent[root(i)] = root(j)

    groups: dict[int, list[int]] = {}
    for i in range(len(nodes)):
        groups.setdefault(root(i), []).append(i)

    programmes = []
    for members in sorted(groups.values(), key=lambda m: -len({nodes[i][0] for i in m})):
        in_runs = sorted({nodes[i][0] for i in members})
        gene_sets = [nodes[i][2] for i in members]
        core = set.intersection(*gene_sets) if gene_sets else set()
        every = set.union(*gene_sets) if gene_sets else set()
        # a group can chain together modules that do not all share a gene, so the
        # strict core can be empty; the genes in most members say more there
        counts = {g: sum(g in s for s in gene_sets) for g in every}
        most = {g for g, n in counts.items() if n * 2 >= len(gene_sets)}
        programmes.append([state, len(in_runs), len(runs), len(members),
                           "; ".join(sorted({nodes[i][1] for i in members})),
                           " ".join(sorted(core)), " ".join(sorted(most)),
                           " ".join(sorted(every))])
    return matches, programmes


def compare(runs: dict[str, dict], out_dir: Path, module_threshold: float = 0.3) -> dict:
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

    matches, programmes = [], []
    for s in states:
        m, g = match_modules(runs, s, module_threshold)
        matches += m
        programmes += g
    write_csv(out_dir / "module_matches.csv",
              ["run_a", "run_b", "state", "module_in_a", "closest_in_b", "jaccard", "verdict"],
              matches)
    write_csv(out_dir / "module_programmes.csv",
              ["state", "in_runs", "of_runs", "modules", "names_used",
               "genes_in_every_member", "genes_in_most_members", "all_genes"],
              programmes)

    return mean_jaccard


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("cohort", type=Path, help="Directory holding the run directories.")
    p.add_argument("--module-threshold", type=float, default=0.3,
                   help="gene overlap at which two modules count as the same programme")
    p.add_argument("--out", type=Path, default=None, help="Default: the cohort directory.")
    args = p.parse_args()

    runs = load_runs(args.cohort)
    if len(runs) < 2:
        p.error(f"need at least 2 passing runs, found {len(runs)}")
    out = args.out or args.cohort
    out.mkdir(parents=True, exist_ok=True)
    mean = compare(runs, out, args.module_threshold)
    print(f"{len(runs)} runs compared; mean gene Jaccard per state:")
    for s, v in mean.items():
        print(f"  {s}: {v}")
    print(f"CSVs written to {out}")


if __name__ == "__main__":
    main()
