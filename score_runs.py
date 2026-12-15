#!/usr/bin/env python3
"""Score agent blueprints against the answer key from pseudobulk_de.py.

    python score_runs.py ~/nbp_runs/<cohort>/*_run0* --de de_thca.csv --out scores.csv

For every run and state it reports how much of the blueprint the data agrees
with: how many of the agent's genes really change (precision), how many of the
changed genes it named (recall), whether the directions match, and how well its
fold changes line up with the measured ones. The negative controls are scored
too: they should not change.

Random gene lists of the same size give the floor, so a score can be read
against what no knowledge at all would get.

An agent gene that is not testable in the data (too few counts, or absent) is
not counted as a mistake; those genes are listed separately, as the plan asks.
"""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

RANDOM_LISTS = 2000   # how many random gene lists the floor is averaged over


def read_blueprint(run_dir: Path) -> pd.DataFrame:
    """The agent's numbers, from the parameter table written after the run."""
    path = run_dir / "params.csv"
    if not path.exists():
        raise SystemExit(f"no params.csv in {run_dir}; was the run finished?")
    t = pd.read_csv(path)
    t["is_control"] = t["is_control"].astype(str).str.lower() == "true"
    t["is_baseline"] = t["is_baseline"].astype(str).str.lower() == "true"
    return t


def score_state(agent: pd.DataFrame, truth: pd.DataFrame, controls: list[str],
                rng: np.random.Generator) -> tuple[dict, pd.DataFrame]:
    """Compare one state's blueprint with the answer key for that state."""
    truth = truth.set_index("gene")
    testable = set(truth.index)
    changed = set(truth.index[truth["verdict"] != "unchanged"])

    named = agent[agent["lfc"] != 0]["gene"].tolist()        # the agent says: changes here
    flat = agent[agent["lfc"] == 0]["gene"].tolist()         # the agent says: no change
    scored = [g for g in named if g in testable]
    not_testable = sorted(set(named) - testable)

    hits = [g for g in scored if g in changed]
    right_way = [g for g in hits
                 if (truth.loc[g, "verdict"] == "up") == (agent.set_index("gene").loc[g, "lfc"] > 0)]

    # the floor: random gene lists of the same length
    pool = np.array(sorted(testable))
    is_changed = np.isin(pool, sorted(changed))
    draws = [is_changed[rng.choice(len(pool), size=len(scored), replace=False)].mean()
             for _ in range(RANDOM_LISTS)] if scored else [0.0]

    # the agent's fold changes against the measured ones, on its own scored genes
    a = agent.set_index("gene").loc[scored, "lfc"].to_numpy()
    d = truth.loc[scored, "log2FoldChange"].to_numpy()
    keep = ~np.isnan(d)
    rho = spearmanr(a[keep], d[keep])[0] if keep.sum() > 2 else float("nan")

    scored_controls = [g for g in controls if g in testable]
    control_changed = [g for g in scored_controls if g in changed]

    row = {
        "genes_named": len(named),
        "genes_scored": len(scored),
        "genes_not_testable": len(not_testable),
        "precision": round(len(hits) / len(scored), 3) if scored else float("nan"),
        "precision_with_direction": round(len(right_way) / len(scored), 3) if scored else float("nan"),
        "random_precision": round(float(np.mean(draws)), 3),
        "random_precision_p95": round(float(np.quantile(draws, 0.95)), 3),
        "recall": round(len(hits) / len(changed), 3) if changed else float("nan"),
        "lfc_spearman": round(float(rho), 3) if rho == rho else float("nan"),
        "flat_genes": len(flat),
        "controls_scored": len(scored_controls),
        "controls_that_changed": len(control_changed),
        "changed_in_data": len(changed),
    }

    detail = []
    agent_lfc = agent.set_index("gene")["lfc"].to_dict()
    for g in sorted(set(named) | set(flat) | set(controls)):
        kind = ("control" if g in controls else "named" if g in named else "called flat")
        verdict = truth.loc[g, "verdict"] if g in testable else "not testable"
        if kind == "named":
            outcome = ("not testable" if g not in testable else
                       "missed by data" if g not in changed else
                       "right" if g in right_way else "wrong direction")
        else:
            outcome = ("not testable" if g not in testable else
                       "changed anyway" if g in changed else "right")
        detail.append({"gene": g, "kind": kind, "agent_lfc": agent_lfc.get(g, 0.0),
                       "data_log2fc": truth.loc[g, "log2FoldChange"] if g in testable else None,
                       "padj": truth.loc[g, "padj"] if g in testable else None,
                       "data_verdict": verdict, "outcome": outcome})
    # changed genes the agent never mentioned
    for g in sorted(changed - set(named) - set(flat) - set(controls)):
        detail.append({"gene": g, "kind": "not mentioned", "agent_lfc": None,
                       "data_log2fc": truth.loc[g, "log2FoldChange"], "padj": truth.loc[g, "padj"],
                       "data_verdict": truth.loc[g, "verdict"], "outcome": "missed"})
    return row, pd.DataFrame(detail)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("run_dirs", nargs="+", type=Path)
    p.add_argument("--de", type=Path, required=True, help="the answer key from pseudobulk_de.py")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--detail-dir", type=Path, help="where to write one per gene table per run")
    p.add_argument("--across-out", type=Path,
                   help="one table over all the runs: per gene, how often it was named and right")
    p.add_argument("--seed", type=int, default=0)
    args = p.parse_args()

    de = pd.read_csv(args.de)
    rng = np.random.default_rng(args.seed)
    rows, details = [], []
    for run_dir in args.run_dirs:
        blueprint = read_blueprint(run_dir)
        controls = sorted(blueprint[blueprint["is_control"]]["gene"].unique())
        for state in sorted(de["state"].unique()):
            agent = blueprint[(blueprint["state"] == state) & ~blueprint["is_control"]]
            if agent.empty:
                continue
            row, detail = score_state(agent, de[de["state"] == state], controls, rng)
            rows.append({"run": run_dir.name, "state": state, **row})
            details.append(detail.assign(run=run_dir.name, state=state))
            if args.detail_dir:
                args.detail_dir.mkdir(parents=True, exist_ok=True)
                detail.to_csv(args.detail_dir / f"{run_dir.name}_{state}.csv", index=False)

    scores = pd.DataFrame(rows)
    scores.to_csv(args.out, index=False)
    print(scores.to_string(index=False))

    if args.across_out is not None and details:
        across = (pd.concat(details)
                  .groupby(["state", "gene", "kind"])
                  .agg(runs=("outcome", "size"),
                       right=("outcome", lambda c: int((c == "right").sum())),
                       wrong_direction=("outcome", lambda c: int((c == "wrong direction").sum())),
                       missed_by_data=("outcome", lambda c: int((c == "missed by data").sum())),
                       data_log2fc=("data_log2fc", "first"),
                       data_verdict=("data_verdict", "first"))
                  .reset_index()
                  .sort_values(["state", "runs", "right"], ascending=[True, False, False]))
        across["of_runs"] = len(args.run_dirs)
        across.to_csv(args.across_out, index=False)
        print(f"\nacross runs, by gene: {args.across_out}")
        named = across[across["kind"] == "named"]
        print(f"  genes named by every run: {int((named['runs'] == len(args.run_dirs)).sum())}"
              f", of {len(named)} named by any run")
    print(f"\nwrote {args.out}" + (f" and per gene tables in {args.detail_dir}" if args.detail_dir else ""))


if __name__ == "__main__":
    main()
