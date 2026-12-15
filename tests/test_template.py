"""Tests for the NB template, the toy NBP and every template rule."""

import subprocess
import sys
from pathlib import Path

import pytest

from nbp_common import (MIN_CONTROLS, NicheBlueprint, check_placeholders,
                        check_static, find_problems, find_warnings, load_gene_list)
from scenario import load_scenario

ROOT = Path(__file__).parent.parent
TEMPLATE = ROOT / "niche_blueprint_nb.py"
TOY = ROOT / "toy_nbp_nb.py"
SCENARIO = ROOT / "scenarios" / "cd8_toy.jsonc"

CONTROLS = ["Actb", "Gapdh", "Hprt1", "Tbp", "Ppia", "Ywhaz", "Pgk1", "Hmbs", "Cd3e", "Cd8a"]
# A small stand in for the official MGI list, holding the genes the tests use
SYMBOLS = {"Pdcd1", "Havcr2", "Tox", "Itgae", "Cd69", *CONTROLS}


@pytest.fixture
def gene_list(tmp_path):
    path = tmp_path / "mouse.txt"
    path.write_text("\n".join(sorted(SYMBOLS)))
    return path


@pytest.fixture
def nbp():
    return NicheBlueprint(load_scenario(SCENARIO))


@pytest.fixture
def good(nbp):
    """The toy NBP, built in Python, which breaks no rule."""
    nbp.add_module("exhaustion", states=["tumour"], genes=["Pdcd1", "Havcr2", "Tox"])
    nbp.add_module("tissue_residency", states=["gut"], genes=["Itgae", "Cd69"])
    for g in CONTROLS:
        nbp.add_negative_control(g)
    return nbp


def run(script, *args):
    return subprocess.run([sys.executable, str(script), *args],
                          capture_output=True, text=True, cwd=ROOT)


# --- the good toy -------------------------------------------------------

def test_toy_passes_describe(gene_list):
    out = run(TOY, "--scenario", str(SCENARIO), "--gene-list", str(gene_list), "--describe")
    assert out.returncode == 0, out.stderr
    assert "tumour: exhaustion (Pdcd1, Havcr2, Tox)" in out.stdout
    assert "gut: tissue_residency (Itgae, Cd69)" in out.stdout
    assert "Checks: all passed" in out.stdout


def test_toy_passes_static_check():
    check_static(TEMPLATE, TOY)


def test_good_toy_has_no_problems(good):
    assert find_problems(good, SYMBOLS) == []


def test_blank_template_describes_then_fails(gene_list):
    out = run(TEMPLATE, "--scenario", str(SCENARIO), "--gene-list", str(gene_list), "--describe")
    assert out.returncode == 1
    assert "no modules" in out.stdout          # the summary still prints
    assert "has no module" in out.stderr       # and the checks list what is missing


def test_help_works():
    assert run(TEMPLATE, "--help").returncode == 0


def test_missing_gene_list_is_an_error(tmp_path):
    out = run(TOY, "--scenario", str(SCENARIO), "--gene-list", str(tmp_path / "none.txt"))
    assert out.returncode != 0
    assert "no gene list" in out.stderr


# --- M1 rules: one broken rule each --------------------------------------

def test_no_module_on_baseline(nbp):
    with pytest.raises(ValueError, match="baseline"):
        nbp.add_module("x", states=["blood"], genes=["Cd69"])


def test_unknown_state(nbp):
    with pytest.raises(ValueError, match="unknown state"):
        nbp.add_module("x", states=["lung"], genes=["Cd69"])


def test_duplicate_module_name(nbp):
    nbp.add_module("exhaustion", states=["tumour"], genes=["Pdcd1"])
    with pytest.raises(ValueError, match="already registered"):
        nbp.add_module("exhaustion", states=["tumour"], genes=["Tox"])


@pytest.mark.parametrize("states, genes", [([], ["Cd69"]), (["gut"], [])])
def test_module_needs_state_and_gene(nbp, states, genes):
    with pytest.raises(ValueError, match="at least one state and one gene"):
        nbp.add_module("x", states=states, genes=genes)


def test_duplicate_control(nbp):
    nbp.add_negative_control("Actb")
    with pytest.raises(ValueError, match="already registered"):
        nbp.add_negative_control("Actb")


@pytest.mark.parametrize("where", ["module", "gene", "control"])
def test_leftover_placeholder(nbp, where):
    if where == "module":
        nbp.add_module("<<EXAMPLE_MODULE>>", states=["gut"], genes=["Cd69"])
    elif where == "gene":
        nbp.add_module("residency", states=["gut"], genes=["<<EXAMPLE_GENE_A>>"])
    else:
        nbp.add_negative_control("<<EXAMPLE_CONTROL_GENE>>")
    with pytest.raises(RuntimeError, match="placeholder"):
        check_placeholders(nbp)


# --- M2 rules: one broken rule each --------------------------------------

def test_unknown_gene_symbol(good):
    good.add_module("extra", states=["tumour"], genes=["Banana1"])
    assert find_problems(good, SYMBOLS) == ["not a mouse gene symbol: Banana1"]


def test_wrong_case_gets_a_hint(good):
    good.add_module("extra", states=["tumour"], genes=["PDCD1"])  # human style spelling
    assert find_problems(good, SYMBOLS) == [
        "not a mouse gene symbol: PDCD1 (did you mean Pdcd1?)"]


def test_gene_in_module_and_control(nbp):
    nbp.add_module("exhaustion", states=["tumour"], genes=["Pdcd1"])
    nbp.add_module("tissue_residency", states=["gut"], genes=["Cd69", "Actb"])
    for g in CONTROLS:
        nbp.add_negative_control(g)
    assert find_problems(nbp, SYMBOLS) == ["gene is in a module and a control: Actb"]


def test_every_state_needs_a_module(nbp):
    nbp.add_module("exhaustion", states=["tumour"], genes=["Pdcd1"])
    for g in CONTROLS:
        nbp.add_negative_control(g)
    assert find_problems(nbp, SYMBOLS) == ["state 'gut' has no module"]


def test_few_controls_warn_but_pass(nbp):
    nbp.add_module("exhaustion", states=["tumour"], genes=["Pdcd1"])
    nbp.add_module("tissue_residency", states=["gut"], genes=["Cd69"])
    for g in CONTROLS[:3]:
        nbp.add_negative_control(g)
    assert find_problems(nbp, SYMBOLS) == []          # not forced
    assert len(find_warnings(nbp)) == 1               # but reported
    assert "only 3 negative controls" in find_warnings(nbp)[0]


def test_enough_controls_no_warning(good):
    assert find_warnings(good) == []


def test_all_problems_reported_at_once(nbp):
    nbp.add_module("exhaustion", states=["tumour"], genes=["Banana1"])
    assert len(find_problems(nbp, SYMBOLS)) == 2  # bad symbol, gut has no module


# --- the official gene list ----------------------------------------------

def test_plain_gene_list(tmp_path):
    path = tmp_path / "mouse.txt"
    path.write_text("# a comment\nPdcd1\n\nTox\n")
    assert load_gene_list(path) == {"Pdcd1", "Tox"}


def test_mgi_report_keeps_only_genes(tmp_path):
    path = tmp_path / "MRK_List2.rpt"
    path.write_text(
        "MGI Accession ID\tMarker Symbol\tMarker Type\n"
        "MGI:1\tPdcd1\tGene\n"
        "MGI:2\tD1Mit1\tDNA Segment\n"
    )
    assert load_gene_list(path) == {"Pdcd1"}


def test_hgnc_set_keeps_only_approved_symbols(tmp_path):
    path = tmp_path / "human.txt"
    path.write_text(
        "hgnc_id\tsymbol\tname\tlocus_group\tstatus\n"
        "HGNC:1\tPDCD1\tprogrammed cell death 1\tprotein-coding gene\tApproved\n"
        "HGNC:2\tOLDNAME\twithdrawn entry\tother\tEntry Withdrawn\n"
    )
    assert load_gene_list(path) == {"PDCD1"}


# --- static rules: edit only the one function, inline literals ----------

def edited(tmp_path, old, new):
    path = tmp_path / "edited.py"
    path.write_text(TOY.read_text().replace(old, new, 1))
    return path


def test_code_outside_edit_point_changed(tmp_path):
    path = edited(tmp_path, "from nbp_common import", "import os\nfrom nbp_common import")
    with pytest.raises(RuntimeError, match="outside"):
        check_static(TEMPLATE, path)


def test_only_nbp_calls_allowed(tmp_path):
    path = edited(tmp_path, '    nbp.add_negative_control("Actb")',
                  '    genes = ["Actb"]\n    nbp.add_negative_control("Actb")')
    with pytest.raises(RuntimeError, match="only nbp"):
        check_static(TEMPLATE, path)


def test_arguments_must_be_literals(tmp_path):
    path = edited(tmp_path, 'nbp.add_negative_control("Actb")',
                  'nbp.add_negative_control("Ac" + "tb")')
    with pytest.raises(RuntimeError, match="inline literals"):
        check_static(TEMPLATE, path)


def test_template_names_every_method_of_the_prompt():
    # the form and the prompt must describe the same API
    import ast
    tree = ast.parse(TEMPLATE.read_text())
    func = next(n for n in tree.body if isinstance(n, ast.FunctionDef))
    doc = ast.get_docstring(func)
    for method in ["add_module", "add_negative_control", "set_lfc", "set_baseline", "abstain_baseline"]:
        assert method in doc
    assert "--check-params" in ast.get_docstring(tree)
