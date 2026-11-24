"""Load a scenario file (JSONC) and check that it follows the schema."""

import json
import re

REQUIRED = ["species", "cell_type", "baseline_state", "states"]
OPTIONAL = ["age", "sex", "notes"]  # must be present, may be null (null = unspecified)
STATE_FIELDS = ["tissue", "description"]  # M7 adds "perturbation", M9 adds "niche"


class ScenarioError(ValueError):
    """Raised when a scenario file breaks a schema rule."""


def strip_comments(text):
    """Remove // and /* */ comments that are outside of strings."""
    pattern = r'("(?:\\.|[^"\\])*")|//[^\n]*|/\*.*?\*/'
    return re.sub(pattern, lambda m: m.group(1) or "", text, flags=re.S)


def _no_duplicate_keys(pairs):
    """JSON normally keeps the last of two equal keys; we reject them instead."""
    keys = [k for k, _ in pairs]
    dupes = sorted({k for k in keys if keys.count(k) > 1})
    if dupes:
        raise ScenarioError(f"duplicate keys: {dupes}")
    return dict(pairs)


def _is_text(value):
    return isinstance(value, str) and value.strip() != ""


def check_scenario(sc):
    """Raise ScenarioError for the first rule the scenario breaks."""
    # No unknown fields (catches old names like "celltype")
    unknown = set(sc) - set(REQUIRED) - set(OPTIONAL)
    if unknown:
        raise ScenarioError(f"unknown fields: {sorted(unknown)}")

    # Every field is written out; optional ones may be null, but never left out,
    # so nothing is silently treated as a default
    for field in OPTIONAL:
        if field not in sc:
            raise ScenarioError(f"field missing (use null if unspecified): {field}")

    # Required fields exist and are not null
    for field in REQUIRED:
        if sc.get(field) is None:
            raise ScenarioError(f"required field missing or null: {field}")

    # Required text fields are non empty strings; exactly one baseline
    for field in ["species", "cell_type", "baseline_state"]:
        if not _is_text(sc[field]):
            raise ScenarioError(f"{field} must be one non empty string")

    states = sc["states"]
    if not isinstance(states, dict):
        raise ScenarioError("states must be an object of named states")

    # At least two states: the baseline plus one to compare
    if len(states) < 2:
        raise ScenarioError("need at least 2 states")

    # The baseline is one of the states
    if sc["baseline_state"] not in states:
        raise ScenarioError(f"baseline_state '{sc['baseline_state']}' is not in states")

    for name, state in states.items():
        if not isinstance(state, dict):
            raise ScenarioError(f"state '{name}' must be an object")
        # No unknown fields inside a state
        extra = set(state) - set(STATE_FIELDS)
        if extra:
            raise ScenarioError(f"state '{name}' has unknown fields: {sorted(extra)}")
        # Every state has a non empty tissue and description
        for field in STATE_FIELDS:
            if not _is_text(state.get(field)):
                raise ScenarioError(f"state '{name}' needs a {field}")
        # The description is one line
        if "\n" in state["description"]:
            raise ScenarioError(f"state '{name}' description must be one line")


def load_scenario(path):
    """Read a scenario file, check it, and return it as a dict."""
    with open(path) as f:
        sc = json.loads(strip_comments(f.read()), object_pairs_hook=_no_duplicate_keys)
    check_scenario(sc)
    return sc
