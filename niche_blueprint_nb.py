#!/usr/bin/env python3
"""Niche blueprint, negative binomial model.

AGENTS: EDIT ONLY `build_niche_blueprint` at the bottom of this file.
The API is documented in per method docstrings in nbp_common.py
(modules and controls) and nb_model.py (fold changes and baseline
distribution). Verification, after the modules and controls:

    python3 niche_blueprint_nb.py --scenario scenario.jsonc --describe

and after the fold changes and baseline distribution:

    python3 niche_blueprint_nb.py --scenario scenario.jsonc --check-params

Both must end with `Checks: all passed` before the task is done.
"""

from nb_model import NBBlueprint
from nbp_common import run_cli

# ============================================================
# AGENT EDIT POINT
# Edit only inside build_niche_blueprint() below. Do not add new
# helpers, classes or methods. Write every argument as an inline
# literal. Use only the NBBlueprint API.
# ============================================================


def build_niche_blueprint(nbp: NBBlueprint) -> NBBlueprint:
    """Agent: define gene modules, negative controls, fold changes and the
    baseline distribution here.

    API:
      - add_module(name, states, genes)
      - add_negative_control(gene)
      - set_lfc(gene, state, value)
      - set_baseline(gene, mean, dispersion)
      - abstain_baseline(gene)
    """
    # TODO(AGENT): replace the examples below and delete any you do not use.
    #
    # nbp.add_module(
    #     "<<EXAMPLE_MODULE>>",
    #     states=["<<EXAMPLE_STATE>>"],
    #     genes=["<<EXAMPLE_GENE_A>>", "<<EXAMPLE_GENE_B>>"],
    # )
    # nbp.add_negative_control("<<EXAMPLE_CONTROL_GENE>>")
    # nbp.set_lfc("<<EXAMPLE_GENE_A>>", "<<EXAMPLE_STATE>>", 1.0)
    # nbp.set_baseline("<<EXAMPLE_GENE_A>>", 1.0, 0.5)
    # nbp.abstain_baseline("<<EXAMPLE_GENE_B>>")
    return nbp


if __name__ == "__main__":
    run_cli(build_niche_blueprint, "Niche blueprint (negative binomial model).", NBBlueprint)
