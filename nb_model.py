"""Negative binomial (NB) part of the niche blueprint.

Adds the NB numbers on top of the shared NicheBlueprint: log2 fold changes
now (M3 step 1); baseline means, dispersions and the simulator follow.
Nothing here is used by the detection model.
"""

import math
import statistics

from nbp_common import NicheBlueprint

# Means are expected UMI counts per cell at this library size (plan, M3)
REFERENCE_LIBRARY_SIZE = 10_000

# Plausibility ranges for --check-params. PROVISIONAL: the plan requires them
# to be agreed with the supervisor before any scoring, and never changed
# after seeing results.
LFC_RANGE = (-10.0, 10.0)
MAX_BASELINE_MEAN = 1000.0
MAX_DISPERSION = 100.0


def _positive_number(value) -> bool:
    return (not isinstance(value, bool) and isinstance(value, (int, float))
            and math.isfinite(value) and value > 0)


class NBBlueprint(NicheBlueprint):
    """A niche blueprint for the negative binomial model."""

    MODEL_VARIANT = "nb"
    COUNT_LAYER_NOTE = "simulated raw UMI counts"

    def __init__(self, scenario: dict) -> None:
        super().__init__(scenario)
        self._lfc: dict[tuple[str, str], float] = {}
        self._baseline: dict[str, tuple[float, float]] = {}  # gene -> (mean, dispersion)
        self._abstained: list[str] = []

    @property
    def lfcs(self) -> dict[tuple[str, str], float]:
        """The log2 fold changes the agent wrote, keyed by (gene, state)."""
        return dict(self._lfc)

    def module_genes(self) -> set[str]:
        return {g for m in self.modules.values() for g in m.genes}

    def set_lfc(self, gene: str, state: str, value: float) -> None:
        """Set the log2 fold change of a module gene in one non baseline state.

        The value compares the state with the baseline state: +1 means twice
        as high as in the baseline, -1 half as high, 0 no change. Give one
        value for every module gene in every non baseline state, including 0
        where the gene does not change in that state. Negative controls are
        fixed at 0 and take no value.

        Example:
            nbp.set_lfc("gene1", "state1", 1.5)
        """
        if gene in self.controls:
            raise ValueError(f"'{gene}' is a negative control; its fold change is fixed at 0")
        if gene not in self.module_genes():
            raise ValueError(f"'{gene}' is in no module; add it with add_module first")
        if state == self.baseline:
            raise ValueError(f"'{state}' is the baseline; fold changes are relative to it")
        if state not in self.other_states:
            raise ValueError(f"unknown state '{state}'")
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
            raise ValueError(f"fold change for '{gene}' in '{state}' must be a finite number")
        if (gene, state) in self._lfc:
            raise ValueError(f"fold change for '{gene}' in '{state}' already set")
        self._lfc[(gene, state)] = float(value)

    def all_genes(self) -> set[str]:
        return self.module_genes() | set(self.controls)

    def set_baseline(self, gene: str, mean: float, dispersion: float) -> None:
        """Set a gene's mean and dispersion in the baseline state.

        mean: expected UMI count per cell in the baseline state, at a library
        size of 10,000 UMIs per cell. dispersion: alpha in
        Var = mean + alpha * mean**2 (larger = more cell to cell variation).
        Give both for every module gene and every negative control. The means
        in the other states follow from the fold changes.

        Example:
            nbp.set_baseline("gene1", mean=0.5, dispersion=0.3)
        """
        self._check_baseline_gene(gene)
        if not _positive_number(mean):
            raise ValueError(f"baseline mean of '{gene}' must be a number above 0")
        if not _positive_number(dispersion):
            raise ValueError(f"dispersion of '{gene}' must be a number above 0")
        self._baseline[gene] = (float(mean), float(dispersion))

    def abstain_baseline(self, gene: str) -> None:
        """Give no baseline mean and dispersion for a gene you cannot judge.

        The gene then gets the median of the means and dispersions you gave
        for the other genes.

        Example:
            nbp.abstain_baseline("gene1")
        """
        self._check_baseline_gene(gene)
        self._abstained.append(gene)

    def _check_baseline_gene(self, gene: str) -> None:
        if gene not in self.all_genes():
            raise ValueError(f"'{gene}' is in no module and not a control; add it first")
        if gene in self._baseline or gene in self._abstained:
            raise ValueError(f"baseline of '{gene}' already given")

    @property
    def abstained(self) -> tuple[str, ...]:
        return tuple(self._abstained)

    def baseline_mean(self, gene: str) -> float:
        """The gene's baseline mean, or the median of the given means if it abstained."""
        if gene in self._baseline:
            return self._baseline[gene][0]
        return statistics.median(m for m, _ in self._baseline.values())

    def dispersion(self, gene: str) -> float:
        """The gene's dispersion (one per gene, the same in every state)."""
        if gene in self._baseline:
            return self._baseline[gene][1]
        return statistics.median(d for _, d in self._baseline.values())

    def lfc(self, gene: str, state: str) -> float:
        """The fold change used for a gene in a state (0 for the baseline and controls)."""
        if state == self.baseline or gene in self.controls:
            return 0.0
        return self._lfc[(gene, state)]

    def param_problems(self) -> list[str]:
        """Every missing or implausible number (run by --check-params)."""
        problems = []
        lo, hi = LFC_RANGE

        # Every module gene has a fold change in every non baseline state
        for gene in sorted(self.module_genes()):
            for state in self.other_states:
                if (gene, state) not in self._lfc:
                    problems.append(f"missing fold change: '{gene}' in '{state}'")

        # Fold changes inside the agreed range
        for (gene, state), value in sorted(self._lfc.items()):
            if not lo <= value <= hi:
                problems.append(f"fold change of '{gene}' in '{state}' is {value}, "
                                f"outside [{lo}, {hi}]")

        # Every gene has a baseline mean and dispersion, or abstained
        for gene in sorted(self.all_genes()):
            if gene not in self._baseline and gene not in self._abstained:
                problems.append(f"missing baseline: '{gene}' (set_baseline or abstain_baseline)")

        # At least one gene with numbers, so abstained genes have a median to take
        if self._abstained and not self._baseline:
            problems.append("every gene abstained; give at least one baseline")

        # Baseline numbers inside the agreed range
        for gene, (mean, dispersion) in sorted(self._baseline.items()):
            if mean > MAX_BASELINE_MEAN:
                problems.append(f"baseline mean of '{gene}' is {mean}, above {MAX_BASELINE_MEAN}")
            if dispersion > MAX_DISPERSION:
                problems.append(f"dispersion of '{gene}' is {dispersion}, above {MAX_DISPERSION}")

        return problems

    def parameter_table(self) -> list[dict]:
        """One row per gene and state with every number (written by --param-table)."""
        states = [self.baseline] + self.other_states
        rows = []
        for gene in sorted(self.all_genes()):
            modules = ";".join(m.name for m in self.modules.values() if gene in m.genes)
            for state in states:
                rows.append({
                    "gene": gene,
                    "state": state,
                    "is_baseline": state == self.baseline,
                    "modules": modules,
                    "is_control": gene in self.controls,
                    "lfc": self.lfc(gene, state),
                    "mean": round(self.mean(gene, state), 6),
                    "dispersion": self.dispersion(gene),
                    "baseline_policy": "median" if gene in self._abstained else "given",
                })
        return rows

    def mean(self, gene: str, state: str) -> float:
        """Mean in any state, derived so it always agrees with the fold change:
        mean(state) = mean(baseline) * 2 ** lfc(state)."""
        return self.baseline_mean(gene) * 2.0 ** self.lfc(gene, state)

    def sample_counts(self, genes: list[str], state: str, n_cells: int, rng):
        """Draw raw counts (cells x genes) for one state, at the reference library size.

        Each gene g follows a negative binomial with mean mu and dispersion alpha,
        so Var = mu + alpha * mu**2. NumPy parameterises it by n = 1 / alpha and
        p = n / (n + mu), which gives exactly that mean and variance.
        """
        import numpy as np

        mu = np.array([self.mean(g, state) for g in genes])
        n = 1.0 / np.array([self.dispersion(g) for g in genes])
        p = n / (n + mu)
        return rng.negative_binomial(n, p, size=(n_cells, len(genes)))

    def gene_table(self) -> list[dict]:
        """One row per gene, with its numbers in every state (the AnnData var table)."""
        states = [self.baseline] + self.other_states
        rows = []
        for gene in sorted(self.all_genes()):
            row = {
                "gene": gene,
                "modules": ";".join(m.name for m in self.modules.values() if gene in m.genes),
                "is_control": gene in self.controls,
                "dispersion": self.dispersion(gene),
                "baseline_policy": "median" if gene in self._abstained else "given",
            }
            for state in states:
                row[f"lfc_{state}"] = self.lfc(gene, state)
                row[f"mean_{state}"] = self.mean(gene, state)
            rows.append(row)
        return rows
