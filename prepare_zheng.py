#!/usr/bin/env python3
"""Turn one cancer type of the Zheng et al. 2021 10x CD8 data into an AnnData file.

    python prepare_zheng.py THCA --counts GSE156728_THCA_10X.CD8.counts.txt.gz \
        --metadata GSE156728_metadata.txt.gz --out zheng_thca_cd8.h5ad

Keeps the patients that have at least --min-cells CD8 cells in BOTH tissues, so
every state has the same patients. Writes counts plus one row per cell with its
patient, tissue and sample, and prints what it kept.

The published counts are per cell; this script does not normalise or filter
genes. It only selects cells and records who they came from.
"""

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

# the tissue codes used in the published metadata
TISSUES = {"T": "tumour", "N": "adjacent_normal", "P": "blood"}


def load_metadata(path: Path, cancer_type: str) -> pd.DataFrame:
    """Cells of one cancer type from the 10x CD8 part of the atlas."""
    meta = pd.read_csv(path, sep="\t")
    keep = (meta["platform"].str.contains("10X")
            & meta["meta.cluster"].str.startswith("CD8")
            & (meta["cancerType"] == cancer_type))
    meta = meta.loc[keep].set_index("cellID")
    if meta.empty:
        raise SystemExit(f"no 10x CD8 cells for cancer type {cancer_type}")
    return meta


def paired_patients(meta: pd.DataFrame, states: list[str], min_cells: int) -> list[str]:
    """Patients with at least min_cells cells in every one of the states."""
    counts = meta.pivot_table(index="patient", columns="loc", values="meta.cluster",
                             aggfunc="count").fillna(0)
    missing = [s for s in states if s not in counts.columns]
    if missing:
        raise SystemExit(f"tissue code(s) {missing} not in the metadata; "
                         f"it has {sorted(counts.columns)}")
    enough = (counts[states] >= min_cells).all(axis=1)
    return sorted(counts.index[enough])


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("cancer_type", help="e.g. THCA, UCEC, ESCA, RC")
    p.add_argument("--counts", type=Path, required=True)
    p.add_argument("--metadata", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--states", default="N,T",
                   help="tissue codes to keep, baseline first (default N,T)")
    p.add_argument("--min-cells", type=int, default=200,
                   help="a patient needs this many cells in every state (default 200)")
    args = p.parse_args()

    states = args.states.split(",")
    meta = load_metadata(args.metadata, args.cancer_type)
    patients = paired_patients(meta, states, args.min_cells)
    if not patients:
        raise SystemExit(f"no patient has >= {args.min_cells} cells in all of {states}")
    print(f"{len(patients)} patients with >= {args.min_cells} cells in {states}: "
          f"{', '.join(patients)}")

    wanted = set(meta.index[meta["patient"].isin(patients) & meta["loc"].isin(states)])
    header = pd.read_csv(args.counts, sep="\t", nrows=0)
    gene_column = header.columns[0]
    cells = [c for c in header.columns[1:] if c in wanted]
    if not cells:
        raise SystemExit("no cell ids shared between the counts file and the metadata; "
                         "check that both are for the same cancer type")
    print(f"  file holds {len(header.columns) - 1} cells, keeping {len(cells)}")
    if len(cells) < len(wanted):
        print(f"  {len(wanted) - len(cells)} selected cells are not in the counts file")

    # read in blocks of genes, so the whole dense table is never in memory at once
    print(f"reading {args.counts} (this is the slow step)")
    blocks, genes, biggest = [], [], 0.0
    keep = set(cells) | {gene_column}
    for block in pd.read_csv(args.counts, sep="\t", index_col=0,
                             usecols=lambda c: c in keep,
                             dtype={c: np.float32 for c in cells}, chunksize=2000):
        values = block[cells].to_numpy()
        biggest = max(biggest, float(values.max()))
        blocks.append(sparse.csr_matrix(values))
        genes.extend(block.index)
        print(f"  {len(genes)} genes", end="\r")
    gene_by_cell = sparse.vstack(blocks).tocsr()
    print(f"  read {len(genes)} genes x {len(cells)} cells")

    x = pd.DataFrame(index=pd.Index(cells, name="cellID"), columns=pd.Index(genes))
    obs = meta.loc[x.index, ["patient", "loc", "meta.cluster"]].copy()
    obs["tissue"] = obs["loc"].map(TISSUES).fillna(obs["loc"])
    obs["sample"] = obs["patient"] + "_" + obs["loc"]          # one per patient and state
    obs["is_baseline"] = obs["loc"] == states[0]

    cell_by_gene = gene_by_cell.T.tocsr()
    whole = bool(np.allclose(cell_by_gene.data, np.round(cell_by_gene.data)))
    adata = ad.AnnData(cell_by_gene, obs=obs, var=pd.DataFrame(index=x.columns))
    adata.layers["counts"] = adata.X.copy()
    adata.uns["source"] = (f"Zheng et al. 2021 (GSE156728), {args.cancer_type}, 10x CD8; "
                           f"states {states}, min {args.min_cells} cells per patient and state")
    adata.write_h5ad(args.out)

    print(f"\nwrote {args.out}: {adata.n_obs} cells x {adata.n_vars} genes")
    print(f"whole numbers (raw counts): {whole}; largest value {biggest:.0f}")
    print("\ncells per patient and tissue:")
    print(pd.crosstab(obs["patient"], obs["tissue"]).to_string())


if __name__ == "__main__":
    main()