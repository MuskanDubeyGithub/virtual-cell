"""Tests for the NB part of the blueprint (M3)."""

import subprocess
import sys
from pathlib import Path

import pytest

from nb_model import NBBlueprint
from scenario import load_scenario

SCENARIO = Path(__file__).parent.parent / "scenarios" / "cd8_toy.jsonc"


@pytest.fixture
def nbp():
    nbp = NBBlueprint(load_scenario(SCENARIO))
    nbp.add_module("exhaustion", states=["tumour"], genes=["Pdcd1", "Tox"])
    nbp.add_module("tissue_residency", states=["gut"], genes=["Cd69"])
    nbp.add_negative_control("Actb")
    return nbp


# --- set_lfc: the good case -------------------------------------------------

def test_set_and_read_lfc(nbp):
    nbp.set_lfc("Pdcd1", "tumour", 3.0)
    assert nbp.lfcs == {("Pdcd1", "tumour"): 3.0}
    assert nbp.lfc("Pdcd1", "tumour") == 3.0


def test_negative_and_zero_lfc_allowed(nbp):
    nbp.set_lfc("Cd69", "tumour", -1.5)   # down in tumour
    nbp.set_lfc("Pdcd1", "gut", 0)        # no change in gut, written explicitly
    assert nbp.lfc("Cd69", "tumour") == -1.5
    assert nbp.lfc("Pdcd1", "gut") == 0.0


def test_gene_can_have_lfc_in_a_state_outside_its_module(nbp):
    # every module gene needs a value in every non baseline state
    nbp.set_lfc("Cd69", "tumour", 1.0)
    assert nbp.lfc("Cd69", "tumour") == 1.0


def test_baseline_and_controls_are_zero(nbp):
    assert nbp.lfc("Pdcd1", "blood") == 0.0
    assert nbp.lfc("Actb", "tumour") == 0.0


# --- set_lfc: one broken rule each --------------------------------------------

def test_control_cannot_get_lfc(nbp):
    with pytest.raises(ValueError, match="fixed at 0"):
        nbp.set_lfc("Actb", "tumour", 1.0)


def test_gene_must_be_in_a_module(nbp):
    with pytest.raises(ValueError, match="in no module"):
        nbp.set_lfc("Lag3", "tumour", 1.0)


def test_no_lfc_for_baseline(nbp):
    with pytest.raises(ValueError, match="is the baseline"):
        nbp.set_lfc("Pdcd1", "blood", 1.0)


def test_unknown_state(nbp):
    with pytest.raises(ValueError, match="unknown state"):
        nbp.set_lfc("Pdcd1", "lung", 1.0)


@pytest.mark.parametrize("value", [float("nan"), float("inf"), "3", None, True])
def test_value_must_be_a_finite_number(nbp, value):
    with pytest.raises(ValueError, match="finite number"):
        nbp.set_lfc("Pdcd1", "tumour", value)


def test_lfc_cannot_be_set_twice(nbp):
    nbp.set_lfc("Pdcd1", "tumour", 3.0)
    with pytest.raises(ValueError, match="already set"):
        nbp.set_lfc("Pdcd1", "tumour", 2.0)


# --- set_baseline and abstain_baseline (step 2) -------------------------------

def test_set_baseline(nbp):
    nbp.set_baseline("Pdcd1", mean=0.2, dispersion=0.5)
    assert nbp.baseline_mean("Pdcd1") == 0.2
    assert nbp.dispersion("Pdcd1") == 0.5


def test_controls_get_a_baseline_too(nbp):
    nbp.set_baseline("Actb", mean=50, dispersion=0.05)
    assert nbp.baseline_mean("Actb") == 50.0


def test_abstained_gene_gets_the_median(nbp):
    nbp.set_baseline("Pdcd1", mean=0.2, dispersion=0.5)
    nbp.set_baseline("Tox", mean=1.0, dispersion=0.3)
    nbp.set_baseline("Actb", mean=50, dispersion=0.1)
    nbp.abstain_baseline("Cd69")
    assert nbp.abstained == ("Cd69",)
    assert nbp.baseline_mean("Cd69") == 1.0   # median of 0.2, 1.0, 50
    assert nbp.dispersion("Cd69") == 0.3      # median of 0.5, 0.3, 0.1


def test_baseline_gene_must_be_known(nbp):
    with pytest.raises(ValueError, match="in no module and not a control"):
        nbp.set_baseline("Lag3", mean=1, dispersion=1)


@pytest.mark.parametrize("mean, dispersion, what", [
    (0, 0.5, "mean"), (-1, 0.5, "mean"), (float("nan"), 0.5, "mean"), ("1", 0.5, "mean"),
    (1, 0, "dispersion"), (1, -0.2, "dispersion"), (1, float("inf"), "dispersion"),
])
def test_baseline_numbers_must_be_positive(nbp, mean, dispersion, what):
    with pytest.raises(ValueError, match=f"{what} of 'Pdcd1' must be a number above 0"):
        nbp.set_baseline("Pdcd1", mean=mean, dispersion=dispersion)


@pytest.mark.parametrize("first", ["set", "abstain"])
def test_baseline_given_only_once(nbp, first):
    if first == "set":
        nbp.set_baseline("Pdcd1", mean=0.2, dispersion=0.5)
    else:
        nbp.abstain_baseline("Pdcd1")
    with pytest.raises(ValueError, match="already given"):
        nbp.set_baseline("Pdcd1", mean=0.3, dispersion=0.5)
    with pytest.raises(ValueError, match="already given"):
        nbp.abstain_baseline("Pdcd1")


# --- derived means (step 3) ----------------------------------------------------

def test_mean_follows_fold_change(nbp):
    nbp.set_baseline("Pdcd1", mean=0.2, dispersion=0.5)
    nbp.set_lfc("Pdcd1", "tumour", 3.0)
    assert nbp.mean("Pdcd1", "blood") == pytest.approx(0.2)
    assert nbp.mean("Pdcd1", "tumour") == pytest.approx(1.6)   # 0.2 * 2**3


def test_mean_goes_down_with_negative_fold_change(nbp):
    nbp.set_baseline("Cd69", mean=4.0, dispersion=0.5)
    nbp.set_lfc("Cd69", "tumour", -2.0)
    assert nbp.mean("Cd69", "tumour") == pytest.approx(1.0)    # 4 * 2**-2


def test_control_mean_is_the_same_everywhere(nbp):
    nbp.set_baseline("Actb", mean=50, dispersion=0.05)
    assert nbp.mean("Actb", "gut") == nbp.mean("Actb", "tumour") == 50.0


def test_dispersion_is_one_per_gene(nbp):
    nbp.set_baseline("Pdcd1", mean=0.2, dispersion=0.5)
    nbp.set_lfc("Pdcd1", "tumour", 3.0)
    assert nbp.dispersion("Pdcd1") == 0.5   # no state argument: same in every state


# --- --check-params (step 4) ---------------------------------------------------

def complete(nbp):
    """Give the fixture blueprint every number it needs."""
    for gene in ["Pdcd1", "Tox", "Cd69"]:
        for state in ["gut", "tumour"]:
            nbp.set_lfc(gene, state, 1.0)
    for gene in ["Pdcd1", "Tox", "Cd69", "Actb"]:
        nbp.set_baseline(gene, mean=1.0, dispersion=0.5)
    return nbp


def test_complete_blueprint_has_no_param_problems(nbp):
    assert complete(nbp).param_problems() == []


def test_missing_fold_change(nbp):
    nbp.set_lfc("Pdcd1", "tumour", 3.0)   # Pdcd1 in gut, and Tox, Cd69 everywhere missing
    problems = nbp.param_problems()
    assert "missing fold change: 'Pdcd1' in 'gut'" in problems
    assert sum(p.startswith("missing fold change") for p in problems) == 5


def test_missing_baseline(nbp):
    problems = nbp.param_problems()
    assert "missing baseline: 'Actb' (set_baseline or abstain_baseline)" in problems


def test_abstained_gene_is_not_missing(nbp):
    complete(nbp)
    nbp2 = NBBlueprint(load_scenario(SCENARIO))
    nbp2.add_module("exhaustion", states=["tumour"], genes=["Pdcd1"])
    nbp2.add_module("tissue_residency", states=["gut"], genes=["Cd69"])
    for gene in ["Pdcd1", "Cd69"]:
        for state in ["gut", "tumour"]:
            nbp2.set_lfc(gene, state, 0.0)
    nbp2.set_baseline("Pdcd1", mean=1.0, dispersion=0.5)
    nbp2.abstain_baseline("Cd69")
    assert nbp2.param_problems() == []


def test_everyone_abstaining_is_a_problem(nbp):
    for gene in ["Pdcd1", "Tox", "Cd69"]:
        for state in ["gut", "tumour"]:
            nbp.set_lfc(gene, state, 0.0)
    for gene in ["Pdcd1", "Tox", "Cd69", "Actb"]:
        nbp.abstain_baseline(gene)
    assert nbp.param_problems() == ["every gene abstained; give at least one baseline"]


def test_fold_change_out_of_range(nbp):
    complete(nbp)
    nbp._lfc[("Pdcd1", "tumour")] = 12.0
    assert nbp.param_problems() == [
        "fold change of 'Pdcd1' in 'tumour' is 12.0, outside [-10.0, 10.0]"]


def test_baseline_out_of_range(nbp):
    complete(nbp)
    nbp._baseline["Actb"] = (5000.0, 200.0)
    assert nbp.param_problems() == [
        "baseline mean of 'Actb' is 5000.0, above 1000.0",
        "dispersion of 'Actb' is 200.0, above 100.0"]


def test_check_params_on_the_command_line(tmp_path):
    root = Path(__file__).parent.parent
    genes = tmp_path / "mouse.txt"
    genes.write_text("\n".join(["Pdcd1", "Havcr2", "Tox", "Itgae", "Cd69", "Actb", "Gapdh",
                                "Hprt1", "Tbp", "Ppia", "Ywhaz", "Pgk1", "Hmbs", "Cd3e", "Cd8a"]))
    run = lambda script: subprocess.run(
        [sys.executable, str(root / script), "--scenario", str(SCENARIO),
         "--gene-list", str(genes), "--check-params"], capture_output=True, text=True)
    toy = run("toy_nbp_nb.py")
    assert toy.returncode == 0, toy.stderr
    assert "Checks: all passed" in toy.stdout
    blank = run("niche_blueprint_nb.py")
    assert blank.returncode == 1


# --- parameter table (step 5) --------------------------------------------------

def test_parameter_table_has_one_row_per_gene_and_state(nbp):
    rows = complete(nbp).parameter_table()
    assert len(rows) == 4 * 3          # Pdcd1, Tox, Cd69, Actb x blood, gut, tumour
    assert list(rows[0]) == ["gene", "state", "is_baseline", "modules", "is_control",
                             "lfc", "mean", "dispersion", "baseline_policy"]


def test_parameter_table_numbers(nbp):
    complete(nbp)
    rows = {(r["gene"], r["state"]): r for r in nbp.parameter_table()}
    assert rows[("Pdcd1", "blood")]["lfc"] == 0.0
    assert rows[("Pdcd1", "tumour")]["mean"] == 2.0            # 1.0 * 2**1
    assert rows[("Actb", "tumour")]["is_control"] is True
    assert rows[("Actb", "tumour")]["lfc"] == 0.0
    assert rows[("Pdcd1", "gut")]["modules"] == "exhaustion"
    assert rows[("Pdcd1", "gut")]["baseline_policy"] == "given"


def test_parameter_table_on_the_command_line(tmp_path):
    root = Path(__file__).parent.parent
    genes = tmp_path / "mouse.txt"
    genes.write_text("\n".join(["Pdcd1", "Havcr2", "Tox", "Itgae", "Cd69", "Actb", "Gapdh",
                                "Hprt1", "Tbp", "Ppia", "Ywhaz", "Pgk1", "Hmbs", "Cd3e", "Cd8a"]))
    table = tmp_path / "params.csv"
    run = lambda script: subprocess.run(
        [sys.executable, str(root / script), "--scenario", str(SCENARIO),
         "--gene-list", str(genes), "--param-table", str(table)], capture_output=True, text=True)
    out = run("toy_nbp_nb.py")
    assert out.returncode == 0, out.stderr
    lines = table.read_text().splitlines()
    assert len(lines) == 1 + 15 * 3
    assert "Hmbs,blood,True,,True,0.0,1.5,0.1,median" in lines
    table.unlink()
    assert run("niche_blueprint_nb.py").returncode == 1
    assert not table.exists()          # no table when the checks fail
