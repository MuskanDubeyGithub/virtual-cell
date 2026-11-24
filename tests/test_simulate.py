"""Tests for the simulator (M4)."""

import json
import math
import shutil
import subprocess
import sys
from pathlib import Path

import anndata
import numpy as np
import pytest

from nb_model import NBBlueprint
from nbp_common import REFERENCE_LIBRARY_SIZE, build, parse_cells_per_state, simulate
from simulate_run import load_build_fn

ROOT = Path(__file__).parent.parent
TOY = ROOT / "toy_nbp_nb.py"
SCENARIO = ROOT / "scenarios" / "cd8_toy.jsonc"
STATES = ["blood", "gut", "tumour"]
GENES = ["Pdcd1", "Havcr2", "Tox", "Itgae", "Cd69", "Actb", "Gapdh", "Hprt1",
         "Tbp", "Ppia", "Ywhaz", "Pgk1", "Hmbs", "Cd3e", "Cd8a"]


@pytest.fixture(scope="module")
def toy():
    return build(load_build_fn(TOY), SCENARIO, NBBlueprint)


def sim(nbp, n=200, seed=0, samples=3):
    return simulate(nbp, {s: n for s in STATES}, seed, samples, TOY)


@pytest.fixture(scope="module")
def big(toy):
    """Many cells, so averages and zero shares can be compared with the blueprint."""
    return sim(toy, n=5000)


# --- the plan's two tests -------------------------------------------------------

def test_same_seed_gives_identical_data(toy):
    a, b = sim(toy, seed=0), sim(toy, seed=0)
    assert np.array_equal(a.layers["counts"], b.layers["counts"])
    assert a.obs.equals(b.obs) and a.var.equals(b.var)
    ua, ub = dict(a.uns["niche_blueprint"]), dict(b.uns["niche_blueprint"])
    ua.pop("date"), ub.pop("date")   # only the date may differ
    assert ua == ub


def test_different_seed_gives_different_counts(toy):
    assert not np.array_equal(sim(toy, seed=0).layers["counts"], sim(toy, seed=1).layers["counts"])


@pytest.mark.parametrize("state", STATES)
def test_simulated_means_match_the_blueprint(toy, big, state):
    counts = big[big.obs.state == state].to_df()
    n = len(counts)
    for gene in GENES:
        mu, alpha = toy.mean(gene, state), toy.dispersion(gene)
        se = math.sqrt((mu + alpha * mu ** 2) / n)          # how much an average of n wobbles
        assert abs(counts[gene].mean() - mu) < 4 * se, (gene, state)


@pytest.mark.parametrize("state", STATES)
def test_simulated_zero_shares_match_the_blueprint(toy, big, state):
    counts = big[big.obs.state == state].to_df()
    n = len(counts)
    for gene in GENES:
        mu, alpha = toy.mean(gene, state), toy.dispersion(gene)
        p0 = (1 + alpha * mu) ** (-1 / alpha)                 # predicted share of cells with 0
        se = math.sqrt(p0 * (1 - p0) / n)
        assert abs((counts[gene] == 0).mean() - p0) < 4 * se + 1e-9, (gene, state)


# --- the file's contents ----------------------------------------------------------

def test_cells_and_genes(toy):
    a = sim(toy, n=200)
    assert a.shape == (600, 15)
    assert sorted(a.var_names) == sorted(GENES)
    assert a.obs["state"].value_counts().to_dict() == {"blood": 200, "gut": 200, "tumour": 200}
    assert list(a.obs["state"].cat.categories) == STATES


def test_counts_are_whole_numbers_in_x_and_layer(toy):
    a = sim(toy)
    assert np.issubdtype(a.layers["counts"].dtype, np.integer)
    assert np.array_equal(a.X, a.layers["counts"])
    assert (a.layers["counts"] >= 0).all()


def test_pseudo_samples(toy):
    a = sim(toy, n=200, samples=3)
    for state in STATES:
        sizes = a.obs[a.obs.state == state]["sample"].value_counts()
        sizes = sizes[sizes > 0]
        assert sorted(sizes.index) == [f"{state}_s1", f"{state}_s2", f"{state}_s3"]
        assert sorted(sizes.tolist()) == [66, 67, 67]


def test_cell_table(toy):
    a = sim(toy)
    assert (a.obs["library_size"] == REFERENCE_LIBRARY_SIZE).all()
    assert a.obs["is_baseline"].tolist() == [s == "blood" for s in a.obs["state"]]


def test_gene_table_holds_the_blueprint(toy):
    a = sim(toy)
    row = a.var.loc["Pdcd1"]
    assert row["modules"] == "exhaustion" and not row["is_control"]
    assert row["lfc_tumour"] == 3.0 and row["mean_tumour"] == pytest.approx(1.6)
    assert a.var.loc["Actb", "is_control"] and a.var.loc["Actb", "lfc_gut"] == 0.0
    assert a.var.loc["Hmbs", "baseline_policy"] == "median"


def test_record_of_how_it_was_made(toy):
    record = sim(toy, seed=7).uns["niche_blueprint"]
    assert record["seed"] == 7 and record["model_variant"] == "nb"
    assert record["nbp_file"] == "toy_nbp_nb.py" and len(record["nbp_sha256"]) == 64
    assert json.loads(record["scenario"])["cell_type"] == "CD8 T cell"
    assert json.loads(record["cells_per_state"]) == {"blood": 200, "gut": 200, "tumour": 200}
    assert set(json.loads(record["versions"])) == {"python", "numpy", "anndata", "pandas"}


def test_cells_per_state_one_number_or_per_state():
    assert parse_cells_per_state("100", STATES) == {"blood": 100, "gut": 100, "tumour": 100}
    assert parse_cells_per_state("blood=5,gut=6,tumour=7", STATES) == {
        "blood": 5, "gut": 6, "tumour": 7}
    with pytest.raises(ValueError, match="exactly these states"):
        parse_cells_per_state("blood=5,gut=6", STATES)


# --- the command line ------------------------------------------------------------

@pytest.fixture
def gene_list(tmp_path):
    path = tmp_path / "mouse.txt"
    path.write_text("\n".join(GENES))
    return path


def cli(script, *args, gene_list):
    return subprocess.run([sys.executable, str(script), "simulate", "--scenario", str(SCENARIO),
                           "--gene-list", str(gene_list), *args],
                          capture_output=True, text=True, cwd=ROOT)


def test_simulate_command_writes_a_file(tmp_path, gene_list):
    out = tmp_path / "sim.h5ad"
    res = cli(TOY, "--cells-per-state", "50", "--seed", "3", "--out", str(out), gene_list=gene_list)
    assert res.returncode == 0, res.stderr
    a = anndata.read_h5ad(out)
    assert a.shape == (150, 15) and a.uns["niche_blueprint"]["seed"] == 3


def test_simulate_needs_out(gene_list):
    res = cli(TOY, gene_list=gene_list)
    assert res.returncode != 0 and "needs --out" in res.stderr


def test_unfinished_blueprint_is_not_simulated(tmp_path, gene_list):
    out = tmp_path / "sim.h5ad"
    res = cli(ROOT / "niche_blueprint_nb.py", "--out", str(out), gene_list=gene_list)
    assert res.returncode == 1 and not out.exists()


def test_simulate_a_run_folder(tmp_path):
    run = tmp_path / "run01"
    run.mkdir()
    shutil.copy(TOY, run / "niche_blueprint_nb.py")
    shutil.copy(SCENARIO, run / "scenario.jsonc")
    (run / "run.json").write_text(json.dumps({"model": "test-model", "effort": "high"}))
    res = subprocess.run([sys.executable, str(ROOT / "simulate_run.py"), str(run),
                          "--cells-per-state", "30"], capture_output=True, text=True)
    if "no gene list" in res.stderr or not (ROOT / "gene_lists" / "mouse.txt").exists():
        pytest.skip("needs gene_lists/mouse.txt")
    assert res.returncode == 0, res.stderr
    record = anndata.read_h5ad(run / "sim_nb.h5ad").uns["niche_blueprint"]
    assert record["agent_model"] == "test-model" and record["agent_effort"] == "high"
