#!/usr/bin/env python3
"""Simulate cells from the blueprint of a finished authoring run.

Uses the current code of this repository and leaves the run folder's own
copies untouched, so runs made before the simulator existed can be simulated.

    python simulate_run.py ~/nbp_runs/cd8_toy_nb_claude_opus_5_5_high/261124_run03 \
        --cells-per-state 2000 --seed 0

Writes sim_nb.h5ad into the run folder unless --out is given.
"""

import argparse
import importlib.util
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO))  # the run's template then imports this repository's code

from nb_model import NBBlueprint  # noqa: E402
from nbp_common import (build, default_gene_list, find_problems, load_gene_list,  # noqa: E402
                        parse_cells_per_state, read_run_info, simulate)

TEMPLATES = {"nb": ("niche_blueprint_nb.py", NBBlueprint)}


def load_build_fn(path: Path):
    spec = importlib.util.spec_from_file_location("agent_blueprint", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.build_niche_blueprint


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("run_dir", type=Path)
    p.add_argument("--model-variant", default="nb", choices=sorted(TEMPLATES))
    p.add_argument("--cells-per-state", default="2000")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--samples-per-state", type=int, default=3)
    p.add_argument("--out", type=Path, default=None)
    args = p.parse_args()

    run_dir = args.run_dir.expanduser().resolve()
    template, blueprint_cls = TEMPLATES[args.model_variant]
    nbp_file = run_dir / template
    if not nbp_file.exists():
        p.error(f"no {template} in {run_dir}")

    nbp = build(load_build_fn(nbp_file), run_dir / "scenario.jsonc", blueprint_cls)
    gene_list = default_gene_list(nbp.scenario["species"])
    problems = find_problems(nbp, load_gene_list(gene_list)) + nbp.param_problems()
    if problems:
        print("Cannot simulate, the blueprint fails its checks:", *problems,
              sep="\n  - ", file=sys.stderr)
        sys.exit(1)

    states = [nbp.baseline] + nbp.other_states
    cells = parse_cells_per_state(args.cells_per_state, states)
    adata = simulate(nbp, cells, args.seed, args.samples_per_state,
                     nbp_file, read_run_info(run_dir))
    out = args.out or run_dir / f"sim_{args.model_variant}.h5ad"
    adata.write_h5ad(out)
    print(f"Wrote {out}: {adata.n_obs} cells x {adata.n_vars} genes, seed {args.seed}")


if __name__ == "__main__":
    main()
