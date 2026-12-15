#!/usr/bin/env python3
"""Answer key for the realism check: what really changes between the states.

    python pseudobulk_de.py zheng_thca_cd8.h5ad --baseline adjacent_normal \
        --out de_thca.csv

Adds up the counts of all cells of one sample (one patient in one tissue), so
each sample becomes one column, then runs PyDESeq2 for every state against the
baseline. Writes one row per gene and state: the log2 fold change, the adjusted
p value and the verdict (up, down or unchanged).

Samples are paired where the same patient appears in several states, so the
patient is part of the design and each patient acts as their own control.

The thresholds are fixed here and are not tuned per dataset.
"""

import argparse
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

PADJ = 0.05          # a gene counts as changed below this adjusted p value
MIN_LOG2FC = 1.0     # and above this size of change (1 = twice as much)
MIN_TOTAL_COUNTS = 10  # genes below this across all samples are not testable


def pseudobulk(adata: ad.AnnData, sample_key: str, state_key: str,
               patient_key: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Sum the counts of each sample; return samples x genes and the sample table."""
    samples = adata.obs[sample_key].astype(str)
    names = sorted(samples.unique())
    rows = np.zeros((len(names), adata.n_vars), dtype=np.int64)
    for i, name in enumerate(names):
        block = adata[samples.values == name].X
        rows[i] = np.asarray(block.sum(axis=0)).ravel().round()

    counts = pd.DataFrame(rows, index=pd.Index(names, name=sample_key),
                          columns=adata.var_names)
    keys = list(dict.fromkeys([sample_key, state_key, patient_key]))  # may be the same column
    info = (adata.obs[keys].astype(str)
            .drop_duplicates().set_index(sample_key, drop=False).loc[names])
    info["cells"] = samples.value_counts().loc[names].to_numpy()
    return counts, info


def run_deseq(counts: pd.DataFrame, info: pd.DataFrame, state_key: str,
              patient_key: str, baseline: str, paired: bool) -> pd.DataFrame:
    """One DESeq2 table per state against the baseline."""
    terms = [f"C({patient_key})", f'C({state_key}, contr.treatment(base="{baseline}"))']
    design = "~" + " + ".join(terms if paired else terms[1:])
    dds = DeseqDataSet(counts=counts, metadata=info, design=design,
                       refit_cooks=True, quiet=True)
    dds.deseq2()

    tables = []
    for state in sorted(set(info[state_key]) - {baseline}):
        stats = DeseqStats(dds, contrast=[state_key, state, baseline], quiet=True)
        stats.summary()
        t = stats.results_df.reset_index().rename(columns={"index": "gene"})
        t["state"] = state
        changed = t["padj"].lt(PADJ) & t["log2FoldChange"].abs().gt(MIN_LOG2FC)
        t["verdict"] = np.where(~changed, "unchanged",
                                np.where(t["log2FoldChange"] > 0, "up", "down"))
        tables.append(t)
    return pd.concat(tables, ignore_index=True)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("h5ad", type=Path)
    p.add_argument("--baseline", required=True, help="the state the others are compared with")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--sample-key", default="sample")
    p.add_argument("--state-key", default="tissue")
    p.add_argument("--patient-key", default="patient")
    p.add_argument("--unpaired", action="store_true",
                   help="leave the patient out of the design (default: paired)")
    args = p.parse_args()

    adata = ad.read_h5ad(args.h5ad)
    for key in [args.sample_key, args.state_key, args.patient_key]:
        if key not in adata.obs:
            raise SystemExit(f"'{key}' is not a column of obs; it has {list(adata.obs)}")
    if args.baseline not in set(adata.obs[args.state_key]):
        raise SystemExit(f"baseline '{args.baseline}' is not a state; "
                         f"the states are {sorted(set(adata.obs[args.state_key]))}")

    counts, info = pseudobulk(adata, args.sample_key, args.state_key, args.patient_key)
    print(f"{len(counts)} samples, {counts.shape[1]} genes")
    print(pd.crosstab(info[args.patient_key], info[args.state_key]).to_string())

    # every patient in every state means the patient can go in the design
    complete = pd.crosstab(info[args.patient_key], info[args.state_key])
    paired = not args.unpaired and bool((complete > 0).all().all())
    print(f"\ndesign: {'patient + state (paired)' if paired else 'state only'}")

    testable = counts.sum(axis=0) >= MIN_TOTAL_COUNTS
    dropped = sorted(counts.columns[~testable])
    counts = counts.loc[:, testable]
    print(f"{testable.sum()} genes testable, {len(dropped)} dropped "
          f"(under {MIN_TOTAL_COUNTS} counts in total)")

    table = run_deseq(counts, info, args.state_key, args.patient_key, args.baseline, paired)
    table.to_csv(args.out, index=False)

    args.out.with_suffix(".dropped.txt").write_text("\n".join(dropped) + "\n")
    meta = {"h5ad": str(args.h5ad), "baseline": args.baseline, "paired": paired,
            "samples": len(info), "genes_tested": int(testable.sum()),
            "genes_dropped": len(dropped), "padj": PADJ, "min_log2fc": MIN_LOG2FC,
            "min_total_counts": MIN_TOTAL_COUNTS}
    args.out.with_suffix(".json").write_text(json.dumps(meta, indent=2))

    print(f"\nwrote {args.out}")
    print(table.groupby(["state", "verdict"]).size().to_string())


if __name__ == "__main__":
    main()
