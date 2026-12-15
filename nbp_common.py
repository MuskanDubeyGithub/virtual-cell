"""Parts of the niche blueprint that name no model.

Both templates (NB and, later, detection) import this module, so the
scenario handling, the gene modules and controls, the placeholder check
and --describe are written once.
"""

import argparse
import ast
import copy
import csv
import json
import sys
from dataclasses import dataclass
from pathlib import Path

from scenario import load_scenario

# Any of these in a name means the agent left example text in place.
PLACEHOLDER_MARKERS = ("<<", ">>", "EXAMPLE_")


@dataclass(frozen=True)
class ModuleSpec:
    """A named gene program tied to one or more non baseline states."""

    name: str
    states: tuple[str, ...]
    genes: tuple[str, ...]


class NicheBlueprint:
    """What the agent writes: gene modules per state and a control set."""

    def __init__(self, scenario: dict) -> None:
        self._scenario = scenario
        self._modules: dict[str, ModuleSpec] = {}
        self._controls: list[str] = []

    @property
    def scenario(self) -> dict:
        return self._scenario

    @property
    def baseline(self) -> str:
        return self._scenario["baseline_state"]

    @property
    def other_states(self) -> list[str]:
        return [s for s in self._scenario["states"] if s != self.baseline]

    @property
    def modules(self) -> dict[str, ModuleSpec]:
        return dict(self._modules)

    @property
    def controls(self) -> tuple[str, ...]:
        return tuple(self._controls)

    def add_module(self, name: str, states: list[str], genes: list[str]) -> None:
        """Register a named gene program for one or more non baseline states.

        A module can mix genes that go up and genes that go down; the
        direction is set per gene and state later, not per module.
        A gene may belong to more than one module.

        Example:
            nbp.add_module("module1", states=["state1"], genes=["gene1", "gene2"])
        """
        if name in self._modules:
            raise ValueError(f"module already registered: {name}")
        for state in states:
            if state == self.baseline:
                raise ValueError(f"module '{name}': the baseline '{state}' cannot have a module")
            if state not in self.other_states:
                raise ValueError(f"module '{name}': unknown state '{state}'")
        if not states or not genes:
            raise ValueError(f"module '{name}' needs at least one state and one gene")
        self._modules[name] = ModuleSpec(name, tuple(states), tuple(genes))

    def add_negative_control(self, gene: str) -> None:
        """Register a gene expected not to change in any state (effect fixed at 0).

        Example:
            nbp.add_negative_control("gene1")
        """
        if gene in self._controls:
            raise ValueError(f"control already registered: {gene}")
        self._controls.append(gene)

    def param_problems(self) -> list[str]:
        """Problems with the model's numbers; each model fills this in."""
        return []

    def parameter_table(self) -> list[dict]:
        """One row per gene and state with the model's numbers; each model fills this in."""
        return []

    def gene_table(self) -> list[dict]:
        """One row per gene with the model's numbers; each model fills this in."""
        raise NotImplementedError("this blueprint has no model to simulate from")

    def sample_counts(self, genes, state, n_cells, rng):
        """Draw cells x genes for one state; each model fills this in."""
        raise NotImplementedError("this blueprint has no model to simulate from")

    def describe(self) -> str:
        """Readable summary, printed by --describe."""
        sc = self._scenario
        lines = [f"{sc['cell_type']} ({sc['species']}), baseline: {self.baseline}"]
        for state in self.other_states:
            mods = [m for m in self._modules.values() if state in m.states]
            if mods:
                text = "; ".join(f"{m.name} ({', '.join(m.genes)})" for m in mods)
            else:
                text = "no modules"
            lines.append(f"  {state}: {text}")
        lines.append(f"  controls: {', '.join(self._controls) or 'none'}")
        return "\n".join(lines)


def check_placeholders(nbp: NicheBlueprint) -> None:
    """Raise if any <<EXAMPLE_*>> text survived into a name."""
    bad = []
    for m in nbp.modules.values():
        for value in (m.name, *m.genes):
            if any(mark in value for mark in PLACEHOLDER_MARKERS):
                bad.append(value)
    bad += [g for g in nbp.controls if any(mark in g for mark in PLACEHOLDER_MARKERS)]
    if bad:
        raise RuntimeError(f"placeholder text still present: {bad}")


EDIT_POINT = "build_niche_blueprint"


def _strip_edit_point(tree: ast.Module) -> str:
    """The file's code with the body of the edit point removed."""
    tree = copy.deepcopy(tree)
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name == EDIT_POINT:
            node.body = []
    return ast.dump(tree)


def check_static(template_path, edited_path) -> None:
    """Check an edited template without running it.

    1. Nothing outside build_niche_blueprint() changed.
    2. Inside it, every line is a call nbp.<method>(...) whose arguments are
       inline literals, so the blueprint can be read by parsing the file.
    """
    template = ast.parse(Path(template_path).read_text())
    edited = ast.parse(Path(edited_path).read_text())
    if _strip_edit_point(template) != _strip_edit_point(edited):
        raise RuntimeError(f"code outside {EDIT_POINT}() was changed")

    func = next(n for n in edited.body
                if isinstance(n, ast.FunctionDef) and n.name == EDIT_POINT)
    for stmt in func.body:
        if isinstance(stmt, ast.Expr) and isinstance(stmt.value, ast.Constant):
            continue  # the docstring
        if isinstance(stmt, ast.Return):
            continue
        call = stmt.value if isinstance(stmt, ast.Expr) else None
        if not (isinstance(call, ast.Call)
                and isinstance(call.func, ast.Attribute)
                and isinstance(call.func.value, ast.Name)
                and call.func.value.id == "nbp"):
            raise RuntimeError(f"line {stmt.lineno}: only nbp.<method>(...) calls are allowed")
        for arg in [*call.args, *(k.value for k in call.keywords)]:
            try:
                ast.literal_eval(arg)
            except ValueError:
                raise RuntimeError(
                    f"line {stmt.lineno}: arguments must be inline literals"
                ) from None


# ---- M2 checks ---------------------------------------------------------

MIN_CONTROLS = 10  # a starting value to tune
GENE_LIST_DIR = Path(__file__).parent / "gene_lists"


def load_gene_list(path) -> set[str]:
    """Official gene symbols for one species.

    Accepts one symbol per line, the MGI report MRK_List2.rpt (mouse;
    tab separated, with a "Marker Symbol" column, keeping only rows whose
    "Marker Type" is "Gene"), or hgnc_complete_set.txt (human; tab
    separated, with a "symbol" column, keeping only approved symbols).
    """
    lines = Path(path).read_text().splitlines()
    header = lines[0].split("\t") if lines else []
    for symbol_column, filter_column, keep in [("Marker Symbol", "Marker Type", "Gene"),
                                               ("symbol", "status", "Approved")]:
        if symbol_column not in header:
            continue
        sym = header.index(symbol_column)
        typ = header.index(filter_column) if filter_column in header else None
        return {row[sym] for row in (l.split("\t") for l in lines[1:])
                if len(row) > sym and row[sym]
                and (typ is None or len(row) <= typ or row[typ] == keep)}
    return {l.strip() for l in lines if l.strip() and not l.startswith("#")}


def default_gene_list(species: str) -> Path:
    return GENE_LIST_DIR / f"{species}.txt"


def find_problems(nbp: NicheBlueprint, symbols: set[str]) -> list[str]:
    """Every rule the blueprint breaks, so all can be fixed in one go."""
    problems = []

    # No leftover example text
    try:
        check_placeholders(nbp)
    except RuntimeError as e:
        problems.append(str(e))

    module_genes = {g for m in nbp.modules.values() for g in m.genes}
    all_genes = module_genes | set(nbp.controls)

    # Gene symbols are valid for the species (exact spelling)
    by_lower = {s.lower(): s for s in symbols}
    for gene in sorted(all_genes):
        if gene in symbols or any(mark in gene for mark in PLACEHOLDER_MARKERS):
            continue
        hint = by_lower.get(gene.lower())
        extra = f" (did you mean {hint}?)" if hint else ""
        problems.append(f"not a {nbp.scenario['species']} gene symbol: {gene}{extra}")

    # No gene is both in a module and a control
    for gene in sorted(module_genes & set(nbp.controls)):
        problems.append(f"gene is in a module and a control: {gene}")

    # Every non baseline state has at least one module
    for state in nbp.other_states:
        if not any(state in m.states for m in nbp.modules.values()):
            problems.append(f"state '{state}' has no module")

    return problems


def find_warnings(nbp: NicheBlueprint) -> list[str]:
    """Things worth a look that do not fail the checks (nothing is forced)."""
    warnings = []
    # Few negative controls make the false positive rate in M5 unstable;
    # reported, not enforced (agreed with Niklas, Nov 2026)
    if len(nbp.controls) < MIN_CONTROLS:
        warnings.append(f"only {len(nbp.controls)} negative controls "
                        f"(fewer than {MIN_CONTROLS} makes the false positive rate less stable)")
    return warnings


def write_summary(nbp: NicheBlueprint, problems: list[str], path,
                  warnings: list[str] | None = None) -> None:
    """What the agent wrote, per state, as JSON (read by compare_runs.py)."""
    genes_per_state = {
        s: sorted({g for m in nbp.modules.values() if s in m.states for g in m.genes})
        for s in nbp.other_states
    }
    summary = {
        "scenario": nbp.scenario,
        "modules": {m.name: {"states": list(m.states), "genes": list(m.genes)}
                    for m in nbp.modules.values()},
        "controls": list(nbp.controls),
        "genes_per_state": genes_per_state,
        "n_genes_per_state": {s: len(g) for s, g in genes_per_state.items()},
        "problems": problems,
        "warnings": warnings or [],
        "passed": not problems,
    }
    Path(path).write_text(json.dumps(summary, indent=2) + "\n")


# ---- M4 simulation -------------------------------------------------------

REFERENCE_LIBRARY_SIZE = 10_000  # every simulated cell has this library size (plan, M4)


def sha256_of(path) -> str:
    import hashlib
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def simulate(nbp: NicheBlueprint, cells_per_state: dict[str, int], seed: int,
             samples_per_state: int = 3, nbp_file=None, run_info: dict | None = None):
    """Simulate cells from a finished blueprint into an AnnData that records how it was made.

    Reads no real data. Every cell has the reference library size. Each state's
    cells are split into pseudo samples so that PyDESeq2 can run on pseudobulk
    counts later. The same blueprint, cell numbers and seed give the same counts.
    """
    import platform
    from datetime import datetime
    from importlib.metadata import version

    import anndata
    import numpy as np
    import pandas as pd

    states = [nbp.baseline] + nbp.other_states
    genes = sorted({g for m in nbp.modules.values() for g in m.genes} | set(nbp.controls))
    rng = np.random.default_rng(seed)

    blocks, obs_rows = [], []
    for state in states:
        n = cells_per_state[state]
        blocks.append(nbp.sample_counts(genes, state, n, rng))
        # pseudo samples: consecutive, near equal blocks of the state's cells
        sample_of = np.repeat(np.arange(samples_per_state), -(-n // samples_per_state))[:n]
        for i in range(n):
            obs_rows.append({
                "state": state,
                "is_baseline": state == nbp.baseline,
                "sample": f"{state}_s{sample_of[i] + 1}",
                "library_size": REFERENCE_LIBRARY_SIZE,
            })
    counts = np.vstack(blocks).astype(np.int32)

    obs = pd.DataFrame(obs_rows)
    obs.index = [f"cell_{i}" for i in range(len(obs))]
    obs["state"] = pd.Categorical(obs["state"], categories=states)
    obs["sample"] = obs["sample"].astype("category")
    var = pd.DataFrame(nbp.gene_table()).set_index("gene")
    var.index.name = None

    adata = anndata.AnnData(X=counts.copy(), obs=obs, var=var)
    adata.layers["counts"] = counts
    adata.uns["niche_blueprint"] = {
        "scenario": json.dumps(nbp.scenario),
        "nbp_file": str(Path(nbp_file).name) if nbp_file else "",
        "nbp_sha256": sha256_of(nbp_file) if nbp_file else "",
        "agent_model": (run_info or {}).get("model", "unknown"),
        "agent_effort": (run_info or {}).get("effort", "unknown"),
        "model_variant": getattr(nbp, "MODEL_VARIANT", "unknown"),
        "seed": seed,
        "cells_per_state": json.dumps(cells_per_state),
        "samples_per_state": samples_per_state,
        "reference_library_size": REFERENCE_LIBRARY_SIZE,
        "versions": json.dumps({"python": platform.python_version(),
                                **{pkg: version(pkg) for pkg in ("numpy", "anndata", "pandas")}}),
        "date": datetime.now().isoformat(timespec="seconds"),
    }
    return adata


def parse_cells_per_state(text: str, states: list[str]) -> dict[str, int]:
    """'2000' for every state, or 'blood=2000,gut=1500,tumour=1000' per state."""
    if "=" not in text:
        return {s: int(text) for s in states}
    given = {k.strip(): int(v) for k, v in (part.split("=") for part in text.split(","))}
    if set(given) != set(states):
        raise ValueError(f"--cells-per-state needs exactly these states: {states}")
    return given


def read_run_info(folder) -> dict:
    """Model and effort from a run's run.json, if the blueprint sits in a run folder."""
    path = Path(folder) / "run.json"
    try:
        return json.loads(path.read_text())
    except (OSError, json.JSONDecodeError):
        return {}


def write_csv(rows: list[dict], path) -> None:
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]) if rows else [])
        writer.writeheader()
        writer.writerows(rows)


def build(build_fn, scenario_path, blueprint_cls=NicheBlueprint) -> NicheBlueprint:
    """Load the scenario and run the agent's function on an empty blueprint."""
    return build_fn(blueprint_cls(load_scenario(scenario_path)))


def run_cli(build_fn, description: str, blueprint_cls=NicheBlueprint) -> None:
    """Command line shared by both templates."""
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("command", nargs="?", choices=["simulate"],
                        help="simulate: turn the finished blueprint into simulated cells.")
    parser.add_argument("--scenario", required=True, help="Path to the scenario .jsonc file.")
    parser.add_argument("--gene-list", type=Path, default=None,
                        help="Official gene symbols (default: gene_lists/<species>.txt).")
    parser.add_argument("--describe", action="store_true",
                        help="Print the blueprint, run the gene checks, and exit.")
    parser.add_argument("--check-params", action="store_true",
                        help="Run the gene checks and the checks on all numbers, and exit.")
    parser.add_argument("--param-table", type=Path, default=None,
                        help="Write every number, one row per gene and state, as CSV "
                             "(only when all checks pass).")
    parser.add_argument("--summary", type=Path, default=None,
                        help="Also write what the blueprint holds, and any problems, as JSON.")
    sim = parser.add_argument_group("simulate")
    sim.add_argument("--cells-per-state", default="2000",
                     help="One number for every state, or e.g. blood=2000,gut=1500,tumour=1000.")
    sim.add_argument("--seed", type=int, default=0)
    sim.add_argument("--samples-per-state", type=int, default=3,
                     help="Pseudo samples per state, for pseudobulk analysis later.")
    sim.add_argument("--out", type=Path, default=None, help="Output .h5ad file.")
    args = parser.parse_args()
    simulating = args.command == "simulate"
    if simulating and args.out is None:
        parser.error("simulate needs --out, e.g. --out sim_nb.h5ad")

    nbp = build(build_fn, args.scenario, blueprint_cls)
    gene_list = args.gene_list or default_gene_list(nbp.scenario["species"])
    if not Path(gene_list).exists():
        parser.error(f"no gene list found at {gene_list}")
    problems = find_problems(nbp, load_gene_list(gene_list))
    if args.check_params or args.param_table or simulating:
        problems += nbp.param_problems()
    warnings = find_warnings(nbp)
    if args.summary:
        write_summary(nbp, problems, args.summary, warnings)

    if args.describe:
        print(nbp.describe())
    if warnings:
        print("\nWarnings:", *warnings, sep="\n  - ", file=sys.stderr)
    if problems:
        print("\nChecks failed:", *problems, sep="\n  - ", file=sys.stderr)
        sys.exit(1)
    if args.param_table:
        write_csv(nbp.parameter_table(), args.param_table)
    if simulating:
        import inspect
        nbp_file = Path(inspect.getfile(build_fn))
        states = [nbp.baseline] + nbp.other_states
        try:
            cells = parse_cells_per_state(args.cells_per_state, states)
        except ValueError as e:
            parser.error(str(e))
        adata = simulate(nbp, cells, args.seed, args.samples_per_state,
                         nbp_file, read_run_info(nbp_file.parent))
        adata.write_h5ad(args.out)
        print(f"Wrote {args.out}: {adata.n_obs} cells x {adata.n_vars} genes, seed {args.seed}")
        return
    if args.describe or args.check_params or args.param_table:
        print("\nChecks: all passed")
        return
    parser.error("nothing to do: use --describe, --check-params or simulate")
