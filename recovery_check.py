#!/usr/bin/env python3
"""Does the scoring pipeline recover fold changes it is known to contain?

Run the three steps on one finished run:

    python simulate_run.py <run_dir> --cells-per-state 2000 --seed 0
    python pseudobulk_de.py <run_dir>/sim_nb.h5ad --baseline <baseline state> \
        --state-key state --patient-key sample --out <run_dir>/de_sim.csv
    python recovery_check.py <run_dir>

The simulated cells were built from the blueprint, so the differential
expression step should give back the blueprint's own fold changes. If it does
not, the fault is in the pipeline, not in the agent, and the scores on real data
cannot be trusted.

Note on the shift this usually reports: DESeq2 divides out each sample's total
counts. Only the blueprint's genes are simulated, so when many of them go up in
one state that state's total goes up too, and normalisation then takes a
constant off every gene's fold change. The slope stays near 1, and the shift
disappears once the directions are compared against the shifted values. On real
data, where a few hundred genes change out of many thousands, the effect is
small.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("run_dir", type=Path)
    p.add_argument("--de", type=Path, help="default <run_dir>/de_sim.csv")
    args = p.parse_args()

    de_path = args.de or args.run_dir / "de_sim.csv"
    for path in [args.run_dir / "params.csv", de_path]:
        if not path.exists():
            raise SystemExit(f"{path} is missing; see the steps at the top of this file")

    de = pd.read_csv(de_path)
    blueprint = pd.read_csv(args.run_dir / "params.csv")
    blueprint["is_control"] = blueprint["is_control"].astype(str).str.lower() == "true"

    worst = 0.0
    for state in sorted(de["state"].unique()):
        truth = de[de["state"] == state].set_index("gene")
        agent = (blueprint[(blueprint["state"] == state) & ~blueprint["is_control"]]
                 .set_index("gene"))
        both = agent.join(truth[["log2FoldChange", "padj", "verdict"]], how="inner")
        if len(both) < 3:
            print(f"{state}: too few shared genes to check")
            continue

        rho = spearmanr(both["lfc"], both["log2FoldChange"])[0]
        slope = np.polyfit(both["lfc"], both["log2FoldChange"], 1)[0]
        shift = float((both["log2FoldChange"] - both["lfc"]).median())
        same = ((both["lfc"] > 0) == ((both["log2FoldChange"] - shift) > 0))
        named = both[both["lfc"] != 0]
        big = named[named["lfc"].abs() > 1]

        print(f"\n{state}: {len(both)} genes in both")
        print(f"  correlation of blueprint and recovered fold changes: {rho:.3f}")
        print(f"  slope {slope:.2f}, median shift {shift:+.2f} (see the note in this file)")
        print(f"  direction right after the shift: {int(same.sum())} of {len(both)}")
        print(f"  blueprint genes above |1|: {int((big['verdict'] != 'unchanged').sum())} "
              f"of {len(big)} called changed")

        bad = both[~same]
        if len(bad):
            print("  disagreeing genes:")
            print(bad[["lfc", "log2FoldChange", "padj"]].to_string())
        worst = max(worst, abs(1 - rho))

    print("\nthe pipeline recovers the blueprint" if worst < 0.2 else
          "\nthe pipeline does NOT recover the blueprint; fix this before trusting real scores")


if __name__ == "__main__":
    main()
