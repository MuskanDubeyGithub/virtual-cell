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
    """Agent: define gene modules, negative controls and fold changes here.

    API:
      - add_module(name, states, genes)
      - add_negative_control(gene)
      - set_lfc(gene, state, value)
    """
    nbp.add_module(
        "exhaustion",
        states=["tumour"],
        genes=["Pdcd1", "Havcr2", "Tox"],
    )
    nbp.add_module(
        "tissue_residency",
        states=["gut"],
        genes=["Itgae", "Cd69"],
    )
    nbp.add_negative_control("Actb")
    nbp.add_negative_control("Gapdh")
    nbp.add_negative_control("Hprt1")
    nbp.add_negative_control("Tbp")
    nbp.add_negative_control("Ppia")
    nbp.add_negative_control("Ywhaz")
    nbp.add_negative_control("Pgk1")
    nbp.add_negative_control("Hmbs")
    nbp.add_negative_control("Cd3e")
    nbp.add_negative_control("Cd8a")
    nbp.set_lfc("Pdcd1", "tumour", 3.0)
    nbp.set_lfc("Havcr2", "tumour", 2.5)
    nbp.set_lfc("Tox", "tumour", 2.0)
    nbp.set_lfc("Itgae", "tumour", 1.0)
    nbp.set_lfc("Cd69", "tumour", 1.5)
    nbp.set_lfc("Pdcd1", "gut", 0.5)
    nbp.set_lfc("Havcr2", "gut", 0.0)
    nbp.set_lfc("Tox", "gut", 0.0)
    nbp.set_lfc("Itgae", "gut", 3.0)
    nbp.set_lfc("Cd69", "gut", 2.5)
    nbp.set_baseline("Pdcd1", mean=0.2, dispersion=0.5)
    nbp.set_baseline("Havcr2", mean=0.1, dispersion=0.6)
    nbp.set_baseline("Tox", mean=0.3, dispersion=0.4)
    nbp.set_baseline("Itgae", mean=0.2, dispersion=0.5)
    nbp.set_baseline("Cd69", mean=1.0, dispersion=0.4)
    nbp.set_baseline("Actb", mean=60, dispersion=0.05)
    nbp.set_baseline("Gapdh", mean=20, dispersion=0.05)
    nbp.set_baseline("Hprt1", mean=0.5, dispersion=0.1)
    nbp.set_baseline("Tbp", mean=0.3, dispersion=0.1)
    nbp.set_baseline("Ppia", mean=15, dispersion=0.05)
    nbp.set_baseline("Ywhaz", mean=3, dispersion=0.1)
    nbp.set_baseline("Pgk1", mean=2, dispersion=0.1)
    nbp.set_baseline("Cd3e", mean=4, dispersion=0.1)
    nbp.set_baseline("Cd8a", mean=3, dispersion=0.1)
    nbp.abstain_baseline("Hmbs")
    return nbp


if __name__ == "__main__":
    run_cli(build_niche_blueprint, "Niche blueprint (negative binomial model).", NBBlueprint)
