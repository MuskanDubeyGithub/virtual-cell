import copy
from pathlib import Path

import pytest

from scenario import ScenarioError, check_scenario, load_scenario

TOY = Path(__file__).parent.parent / "scenarios" / "cd8_toy.jsonc"


@pytest.fixture
def sc():
    return copy.deepcopy(load_scenario(TOY))


def test_toy_scenario_passes(sc):
    check_scenario(sc)  # no error


def test_baseline_must_be_a_state(sc):
    sc["baseline_state"] = "lung"
    with pytest.raises(ScenarioError, match="not in states"):
        check_scenario(sc)


def test_exactly_one_baseline(sc):
    sc["baseline_state"] = ["blood", "gut"]
    with pytest.raises(ScenarioError, match="one non empty string"):
        check_scenario(sc)


def test_state_needs_tissue(sc):
    del sc["states"]["gut"]["tissue"]
    with pytest.raises(ScenarioError, match="needs a tissue"):
        check_scenario(sc)


def test_state_needs_description(sc):
    sc["states"]["gut"]["description"] = "  "
    with pytest.raises(ScenarioError, match="needs a description"):
        check_scenario(sc)


def test_description_is_one_line(sc):
    sc["states"]["gut"]["description"] = "resident memory\ncells"
    with pytest.raises(ScenarioError, match="one line"):
        check_scenario(sc)


@pytest.mark.parametrize("field", ["species", "cell_type", "baseline_state", "states"])
def test_required_field_cannot_be_null(sc, field):
    sc[field] = None
    with pytest.raises(ScenarioError, match="required field"):
        check_scenario(sc)


def test_optional_fields_may_be_null(sc):
    assert sc["age"] is None and sc["sex"] is None and sc["notes"] is None
    check_scenario(sc)  # no error


@pytest.mark.parametrize("field", ["age", "sex", "notes"])
def test_optional_field_cannot_be_left_out(sc, field):
    del sc[field]
    with pytest.raises(ScenarioError, match="use null"):
        check_scenario(sc)


def test_needs_two_states(sc):
    sc["states"] = {"blood": sc["states"]["blood"]}
    with pytest.raises(ScenarioError, match="at least 2 states"):
        check_scenario(sc)


def test_unknown_field_rejected(sc):
    sc["celltype"] = "CD8 T cell"  # old name from the paper repo
    with pytest.raises(ScenarioError, match="unknown fields"):
        check_scenario(sc)


def test_unknown_state_field_rejected(sc):
    sc["states"]["tumour"]["perturbation"] = "none"  # only allowed from M7 on
    with pytest.raises(ScenarioError, match="unknown fields"):
        check_scenario(sc)


def test_duplicate_state_rejected(tmp_path):
    text = TOY.read_text().replace(
        '"tumour":', '"gut": {"tissue": "gut", "description": "x"},\n    "tumour":'
    )
    path = tmp_path / "dupe.jsonc"
    path.write_text(text)
    with pytest.raises(ScenarioError, match="duplicate keys"):
        load_scenario(path)
