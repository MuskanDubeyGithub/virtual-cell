"""Tests for the realism check (M5): pseudobulk, the answer key and the scores."""

import subprocess
import sys
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from prepare_zheng import load_metadata, paired_patients
from pseudobulk_de import MIN_LOG2FC, PADJ, pseudobulk
from score_runs import read_blueprint, score_state

ROOT = Path(__file__).parent.parent


# --- adding up the cells of each sample -------------------------------------

@pytest.fixture
def cells():
    """Four cells: two samples of one patient, two genes."""
    x = np.array([[1, 2], [3, 4], [10, 0], [0, 5]], dtype=np.float32)
    obs = pd.DataFrame({"sample": ["P1_N", "P1_N", "P1_T", "P1_T"],
                        "tissue": ["normal", "normal", "tumour", "tumour"],
                        "patient": ["P1"] * 4},
                       index=[f"c{i}" for i in range(4)])
    return anndata.AnnData(sparse.csr_matrix(x), obs=obs,
                           var=pd.DataFrame(index=["GENE1", "GENE2"]))


def test_pseudobulk_sums_each_sample(cells):
    counts, info = pseudobulk(cells, "sample", "tissue", "patient")
    assert list(counts.index) == ["P1_N", "P1_T"]
    assert counts.loc["P1_N"].tolist() == [4, 6]    # 1+3, 2+4
    assert counts.loc["P1_T"].tolist() == [10, 5]
    assert info.loc["P1_T", "tissue"] == "tumour"
    assert info["cells"].tolist() == [2, 2]


def test_pseudobulk_allows_sample_and_patient_to_be_one_column(cells):
    # simulated cells have no patient; the sample is the only grouping there
    counts, info = pseudobulk(cells, "sample", "tissue", "sample")
    assert list(counts.index) == ["P1_N", "P1_T"]
    assert info.loc["P1_N", "sample"] == "P1_N"


def test_the_thresholds_are_fixed_in_the_code():
    # they are pre-registered, so a change has to be deliberate
    assert (PADJ, MIN_LOG2FC) == (0.05, 1.0)


# --- scoring one blueprint against the answer key ---------------------------

def answer_key(rows):
    return pd.DataFrame(rows, columns=["gene", "log2FoldChange", "padj", "verdict"])


def blueprint(rows):
    return pd.DataFrame(rows, columns=["gene", "lfc"])


@pytest.fixture
def rng():
    return np.random.default_rng(0)


def test_precision_counts_only_testable_genes(rng):
    # A and B change, C does not, D is absent from the data
    agent = blueprint([("A", 2.0), ("B", 1.0), ("C", -2.0), ("D", 3.0)])
    truth = answer_key([("A", 2.5, 0.001, "up"), ("B", -2.0, 0.001, "down"),
                        ("C", 0.1, 0.9, "unchanged")])
    row, _ = score_state(agent, truth, [], rng)
    assert row["genes_named"] == 4
    assert row["genes_scored"] == 3            # D is not in the answer key
    assert row["genes_not_testable"] == 1      # and is not counted as a mistake
    assert row["precision"] == pytest.approx(2 / 3, abs=1e-3)


def test_direction_has_to_match(rng):
    # B changes, but the agent said up where the data says down
    agent = blueprint([("A", 2.0), ("B", 1.0)])
    truth = answer_key([("A", 2.5, 0.001, "up"), ("B", -2.0, 0.001, "down")])
    row, detail = score_state(agent, truth, [], rng)
    assert row["precision"] == 1.0
    assert row["precision_with_direction"] == 0.5
    outcome = dict(zip(detail["gene"], detail["outcome"]))
    assert outcome["A"] == "right" and outcome["B"] == "wrong direction"


def test_recall_is_over_every_changed_gene(rng):
    agent = blueprint([("A", 2.0)])
    truth = answer_key([("A", 2.5, 0.001, "up"), ("B", 3.0, 0.001, "up"),
                        ("C", -3.0, 0.001, "down"), ("D", 0.0, 0.9, "unchanged")])
    row, detail = score_state(agent, truth, [], rng)
    assert row["changed_in_data"] == 3
    assert row["recall"] == pytest.approx(1 / 3, abs=1e-3)
    assert set(detail.loc[detail["kind"] == "not mentioned", "gene"]) == {"B", "C"}


def test_genes_called_flat_are_not_scored_as_claims(rng):
    # a 0 fold change says "no change here"; it is not a gene the agent named
    agent = blueprint([("A", 2.0), ("B", 0.0)])
    truth = answer_key([("A", 2.5, 0.001, "up"), ("B", 0.0, 0.9, "unchanged")])
    row, detail = score_state(agent, truth, [], rng)
    assert row["genes_named"] == 1 and row["flat_genes"] == 1
    assert row["precision"] == 1.0
    assert detail.set_index("gene").loc["B", "outcome"] == "right"


def test_controls_are_scored_the_other_way_round(rng):
    # a control claims no change anywhere, so a change in the data is a miss
    agent = blueprint([("A", 2.0)])
    truth = answer_key([("A", 2.5, 0.001, "up"), ("CTRL1", 0.0, 0.9, "unchanged"),
                        ("CTRL2", 1.5, 0.01, "up")])
    row, detail = score_state(agent, truth, ["CTRL1", "CTRL2"], rng)
    assert row["controls_scored"] == 2
    assert row["controls_that_changed"] == 1
    outcome = dict(zip(detail["gene"], detail["outcome"]))
    assert outcome["CTRL1"] == "right" and outcome["CTRL2"] == "changed anyway"


def test_random_precision_is_the_share_of_changed_genes(rng):
    # 3 of 12 testable genes change, so a random list should score about 0.25
    truth = answer_key([(f"G{i}", 3.0 if i < 3 else 0.0, 0.001 if i < 3 else 0.9,
                         "up" if i < 3 else "unchanged") for i in range(12)])
    agent = blueprint([(f"G{i}", 1.0 + i) for i in range(4)])
    row, _ = score_state(agent, truth, [], rng)
    assert row["random_precision"] == pytest.approx(0.25, abs=0.03)
    assert row["precision"] == pytest.approx(0.75)   # G0 to G2 of G0 to G3


def test_fold_change_correlation_follows_the_ranking(rng):
    genes = [f"G{i}" for i in range(6)]
    agent = blueprint([(g, float(i + 1)) for i, g in enumerate(genes)])
    same = answer_key([(g, float(i + 1), 0.001, "up") for i, g in enumerate(genes)])
    flipped = answer_key([(g, float(6 - i), 0.001, "up") for i, g in enumerate(genes)])
    assert score_state(agent, same, [], rng)[0]["lfc_spearman"] == pytest.approx(1.0)
    assert score_state(agent, flipped, [], rng)[0]["lfc_spearman"] == pytest.approx(-1.0)


# --- reading a finished run -------------------------------------------------

def test_read_blueprint_reads_the_parameter_table(tmp_path):
    (tmp_path / "params.csv").write_text(
        "gene,state,is_baseline,modules,is_control,lfc,mean,dispersion,baseline_policy\n"
        "A,tumour,False,m,False,2.0,1.0,1.0,given\n"
        "CTRL,normal,True,,True,0.0,9.0,0.1,given\n")
    t = read_blueprint(tmp_path)
    assert t["is_control"].tolist() == [False, True]
    assert t["is_baseline"].tolist() == [False, True]


def test_read_blueprint_says_so_when_the_run_is_unfinished(tmp_path):
    with pytest.raises(SystemExit, match="params.csv"):
        read_blueprint(tmp_path)


# --- the scripts run end to end ---------------------------------------------

def test_score_runs_writes_a_table_per_run_and_across_runs(tmp_path):
    run = tmp_path / "run01"
    run.mkdir()
    (run / "params.csv").write_text(
        "gene,state,is_baseline,modules,is_control,lfc,mean,dispersion,baseline_policy\n"
        "A,tumour,False,m,False,2.0,1.0,1.0,given\n"
        "B,tumour,False,m,False,-1.5,1.0,1.0,given\n"
        "CTRL,normal,True,,True,0.0,9.0,0.1,given\n")
    de = tmp_path / "de.csv"
    pd.DataFrame([{"gene": "A", "state": "tumour", "log2FoldChange": 2.0, "padj": 0.01,
                   "verdict": "up"},
                  {"gene": "B", "state": "tumour", "log2FoldChange": 0.1, "padj": 0.9,
                   "verdict": "unchanged"},
                  {"gene": "CTRL", "state": "tumour", "log2FoldChange": 0.0, "padj": 0.9,
                   "verdict": "unchanged"}]).to_csv(de, index=False)

    out = subprocess.run([sys.executable, str(ROOT / "score_runs.py"), str(run),
                          "--de", str(de), "--out", str(tmp_path / "scores.csv"),
                          "--across-out", str(tmp_path / "across.csv"),
                          "--detail-dir", str(tmp_path / "detail")],
                         capture_output=True, text=True, cwd=ROOT)
    assert out.returncode == 0, out.stderr
    scores = pd.read_csv(tmp_path / "scores.csv")
    assert scores.loc[0, "precision"] == pytest.approx(0.5)
    assert scores.loc[0, "controls_that_changed"] == 0
    across = pd.read_csv(tmp_path / "across.csv")
    assert across.loc[across["gene"] == "A", "right"].item() == 1
    assert (tmp_path / "detail" / "run01_tumour.csv").exists()


# --- choosing which patients go into the comparison -------------------------

def metadata_file(tmp_path, rows):
    path = tmp_path / "metadata.txt.gz"
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
    return path


def cell(patient, loc, cluster="CD8.c01.Tex", platform="10X5'", cancer="THCA"):
    return {"cellID": f"{patient}.{loc}.{id(object())}", "cancerType": cancer,
            "patient": patient, "libraryID": "l", "loc": loc,
            "meta.cluster": cluster, "platform": platform}


def test_only_10x_cd8_cells_of_the_cancer_type_are_used(tmp_path):
    path = metadata_file(tmp_path, [
        cell("P1", "T"),
        cell("P1", "T", cluster="CD4.c01.Tn"),          # not CD8
        cell("P1", "T", platform="SmartSeq2"),          # not 10x
        cell("P2", "T", cancer="UCEC"),                 # another cancer type
    ])
    meta = load_metadata(path, "THCA")
    assert len(meta) == 1
    assert meta["patient"].tolist() == ["P1"]


def test_no_cells_of_that_cancer_type_is_an_error(tmp_path):
    path = metadata_file(tmp_path, [cell("P1", "T", cancer="UCEC")])
    with pytest.raises(SystemExit, match="THCA"):
        load_metadata(path, "THCA")


def test_a_patient_needs_enough_cells_in_every_state(tmp_path):
    rows = ([cell("P1", "N") for _ in range(5)] + [cell("P1", "T") for _ in range(5)]
            + [cell("P2", "N") for _ in range(5)] + [cell("P2", "T") for _ in range(2)]
            + [cell("P3", "T") for _ in range(9)])        # no normal tissue at all
    meta = load_metadata(metadata_file(tmp_path, rows), "THCA")
    assert paired_patients(meta, ["N", "T"], 5) == ["P1"]
    assert paired_patients(meta, ["N", "T"], 2) == ["P1", "P2"]
    # P2 has only 2 tumour cells, so it drops out of a tumour only comparison too
    assert paired_patients(meta, ["T"], 5) == ["P1", "P3"]


def test_an_unknown_tissue_code_is_an_error(tmp_path):
    meta = load_metadata(metadata_file(tmp_path, [cell("P1", "T")]), "THCA")
    with pytest.raises(SystemExit, match="not in the metadata"):
        paired_patients(meta, ["N", "T"], 1)
