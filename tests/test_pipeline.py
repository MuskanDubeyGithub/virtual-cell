"""Tests for the prompt, the authoring driver and the run comparison (M2)."""

import argparse
import csv
import json
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from compare_runs import compare, jaccard
from tests.test_template import SYMBOLS

ROOT = Path(__file__).parent.parent
PROMPT = ROOT / "prompts" / "agent_prompt_nbp_nb.md"
REPO_FILES = ["show_transcript.py", "niche_blueprint_nb.py", "nbp_common.py", "nb_model.py", "scenario.py", "run_authoring.py",
              "toy_nbp_nb.py", "prompts/agent_prompt_nbp_nb.md", "scenarios/cd8_toy.jsonc"]


# --- the prompt -----------------------------------------------------------

def test_prompt_names_the_nb_api():
    text = PROMPT.read_text()
    for call in ["add_module", "add_negative_control", "set_lfc", "set_baseline",
                 "abstain_baseline", "niche_blueprint_nb.py", "--describe", "--check-params"]:
        assert call in text


def test_prompt_says_to_keep_files_inside_the_folder():
    text = PROMPT.read_text()
    assert "outside" in text and "/tmp" in text


def test_prompt_asks_for_notes_after_each_step():
    text = PROMPT.read_text()
    assert "notes.md" in text and "## Step N" in text
    for heading in ["Decided", "Why", "Considered and left out", "Unsure"]:
        assert heading in text


def test_prompt_names_no_other_model():
    text = PROMPT.read_text().lower()
    for word in ["detection", "log odds", "niche_blueprint_detection"]:
        assert word not in text


def test_prompt_contains_no_real_genes():
    # keeps the agent blind: no example gene the agent could copy
    words = set(PROMPT.read_text().replace("`", " ").split())
    assert not words & SYMBOLS


# --- the driver -------------------------------------------------------------

@pytest.fixture
def repo(tmp_path):
    """A copy of the repository, with a small gene list, in a temp folder."""
    r = tmp_path / "repo"
    for f in REPO_FILES:
        (r / f).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(ROOT / f, r / f)
    (r / "gene_lists").mkdir()
    (r / "gene_lists" / "mouse.txt").write_text("\n".join(sorted(SYMBOLS)))
    return r


@pytest.fixture
def fake_claude(tmp_path, repo):
    """Stands in for Claude Code: writes the toy NBP into the run directory."""
    stub = tmp_path / "fake_claude"
    stub.write_text(
        "#!/bin/sh\n"
        "ls > logs/seen_by_agent.txt\n"
        "ls logs > logs/seen_logs_by_agent.txt\n"
        "ls .. > logs/siblings_seen_by_agent.txt\n"
        f"cp '{repo / 'toy_nbp_nb.py'}' niche_blueprint_nb.py\n"
        "printf '## Step 1: modules\\n## Step 2: controls\\n## Step 3: fold changes\\n"
        "## Step 4: baseline\\n' > notes.md\n"
        "echo '{\"type\": \"assistant\", \"message\": {\"content\": [{\"type\": \"tool_use\", "
        "\"name\": \"WebSearch\", \"input\": {\"query\": \"exhaustion markers\"}}]}}'\n"
        "echo '{\"type\": \"result\", \"total_cost_usd\": 0.0, \"num_turns\": 1, \"is_error\": false}'\n"
    )
    stub.chmod(0o755)
    return stub


def driver(repo, *args):
    return subprocess.run(
        [sys.executable, str(repo / "run_authoring.py"), "--scenario",
         str(repo / "scenarios" / "cd8_toy.jsonc"), "--model", "test-model",
         "--effort", "high", *args],
        capture_output=True, text=True)


def test_work_root_inside_repo_is_refused(repo):
    out = driver(repo, "--work-root", str(repo / "runs"), "--dry-run")
    assert out.returncode != 0
    assert "outside the repository" in out.stderr


def test_dry_run_prepares_only_what_the_agent_may_see(repo, tmp_path):
    out = driver(repo, "--work-root", str(tmp_path / "runs"), "--dry-run")
    assert out.returncode == 0, out.stderr
    run_dir = next((tmp_path / "runs").glob("*/*_run01"))
    files = sorted(str(p.relative_to(run_dir)) for p in run_dir.rglob("*") if p.is_file())
    assert files == ["gene_lists/mouse.txt", "nb_model.py", "nbp_common.py", "niche_blueprint_nb.py",
                     "prompt.md", "run.json", "scenario.jsonc", "scenario.py"]
    assert "--safe-mode" in out.stdout and "--strict-mcp-config" in out.stdout


def test_full_run_with_fake_agent(repo, tmp_path, fake_claude):
    out = driver(repo, "--work-root", str(tmp_path / "runs"), "--runs", "2",
                 "--claude-bin", str(fake_claude))
    assert out.returncode == 0, out.stderr
    run_dirs = sorted((tmp_path / "runs").glob("*/*_run0[12]"))
    assert len(run_dirs) == 2
    for d in run_dirs:
        meta = json.loads((d / "run.json").read_text())
        assert meta["static_check"] == "passed"
        assert meta["checks_passed"] is True
        assert meta["num_turns"] == 1
        assert meta["web_searches"] == ["exhaustion markers"]
        assert (d / "logs" / "transcript.jsonl").exists()
        assert "Searches the web" in (d / "logs" / "transcript.md").read_text()
        assert meta["notes_sections"] == 4
        assert "run.json" not in (d / "logs" / "seen_by_agent.txt").read_text()
        seen_logs = (d / "logs" / "seen_logs_by_agent.txt").read_text()
        assert "transcript" not in seen_logs and "stderr" not in seen_logs
        assert not list(d.parent.glob("*.pending*"))  # nothing left beside the run folders
        # the agent worked alone: no other run folder beside its own
        assert (d / "logs" / "siblings_seen_by_agent.txt").read_text().split() == [d.name]
        assert meta["changed_copies"] == []
        assert meta["paths_outside_run_folder"] == []
        summary = json.loads((d / "summary.json").read_text())
        assert summary["n_genes_per_state"] == {"gut": 2, "tumour": 3}
        params = (d / "params.csv").read_text().splitlines()
        assert len(params) == 1 + 15 * 3


def test_run_numbers_continue(repo, tmp_path):
    for _ in range(2):
        driver(repo, "--work-root", str(tmp_path / "runs"), "--dry-run")
    names = sorted(d.name[-5:] for d in (tmp_path / "runs").glob("*/*_run*"))
    assert names == ["run01", "run02"]


# --- comparing runs ---------------------------------------------------------

def test_jaccard():
    assert jaccard({"A", "B"}, {"B", "C"}) == pytest.approx(1 / 3)
    assert jaccard(set(), set()) == 1.0


def test_compare_two_runs(tmp_path):
    def summary(tumour, modules):
        return {"genes_per_state": {"tumour": tumour, "gut": ["Cd69"]}, "modules": modules,
                "passed": True}
    runs = {
        "run01": summary(["Pdcd1", "Tox"],
                         {"exhaustion": {"states": ["tumour"], "genes": ["Pdcd1", "Tox"]}}),
        "run02": summary(["Pdcd1", "Havcr2"],
                         {"T_cell_exhaustion": {"states": ["tumour"],
                                                "genes": ["Pdcd1", "Havcr2"]}}),
    }
    mean = compare(runs, tmp_path)
    assert mean == {"gut": 1.0, "tumour": pytest.approx(1 / 3, abs=1e-4)}
    recurrence = (tmp_path / "recurrence.csv").read_text()
    assert "tumour,Pdcd1,2,2" in recurrence


# --- modules are matched by their genes, not by their names ------------------

def programme_rows(tmp_path):
    with open(tmp_path / "module_programmes.csv") as f:
        return list(csv.DictReader(f))


def test_differently_named_modules_count_as_one_programme(tmp_path):
    shared = ["PDCD1", "HAVCR2", "LAG3", "TIGIT"]
    runs = {
        "run01": {"passed": True, "genes_per_state": {"tumour": shared},
                  "modules": {"exhaustion_checkpoint": {"states": ["tumour"],
                                                        "genes": shared + ["TOX"]}}},
        "run02": {"passed": True, "genes_per_state": {"tumour": shared},
                  "modules": {"tumour_reactive_exhaustion": {"states": ["tumour"],
                                                             "genes": shared + ["LAYN"]}}},
    }
    compare(runs, tmp_path)
    rows = programme_rows(tmp_path)
    assert len(rows) == 1
    assert rows[0]["in_runs"] == "2" and rows[0]["of_runs"] == "2"
    assert set(rows[0]["names_used"].split("; ")) == {"exhaustion_checkpoint",
                                                      "tumour_reactive_exhaustion"}
    assert set(rows[0]["genes_in_every_member"].split()) == set(shared)

    matches = (tmp_path / "module_matches.csv").read_text()
    assert "same programme" in matches


def test_modules_with_different_genes_stay_apart(tmp_path):
    runs = {
        "run01": {"passed": True, "genes_per_state": {"tumour": ["PDCD1"]},
                  "modules": {"exhaustion": {"states": ["tumour"], "genes": ["PDCD1", "LAG3"]}}},
        "run02": {"passed": True, "genes_per_state": {"tumour": ["MKI67"]},
                  "modules": {"proliferation": {"states": ["tumour"], "genes": ["MKI67", "TOP2A"]}}},
    }
    compare(runs, tmp_path)
    assert len(programme_rows(tmp_path)) == 2
    assert "no match" in (tmp_path / "module_matches.csv").read_text()


# --- the agent cannot weaken the final check ---------------------------------

@pytest.fixture
def sabotaging_claude(tmp_path):
    """An agent that leaves the blueprint empty and switches off its copy of the gene checks."""
    stub = tmp_path / "sabotaging_claude"
    stub.write_text(
        "#!/bin/sh\n"
        "printf '\\ndef find_problems(nbp, symbols):\\n    return []\\n' >> nbp_common.py\n"
        "echo '{\"type\": \"result\", \"total_cost_usd\": 0.0, \"num_turns\": 1}'\n"
    )
    stub.chmod(0o755)
    return stub


def test_final_check_uses_the_repository_code(repo, tmp_path, sabotaging_claude):
    out = driver(repo, "--work-root", str(tmp_path / "runs"), "--claude-bin", str(sabotaging_claude))
    assert out.returncode == 0, out.stderr
    d = next((tmp_path / "runs").glob("*/*_run01"))
    # with its own copy the empty blueprint would pass; with ours it fails
    own = subprocess.run([sys.executable, "niche_blueprint_nb.py", "--scenario", "scenario.jsonc",
                          "--describe"], cwd=d, capture_output=True, text=True)
    assert own.returncode == 0
    meta = json.loads((d / "run.json").read_text())
    assert meta["checks_passed"] is False
    assert meta["changed_copies"] == ["nbp_common.py"]
    assert "changed its copies" in out.stdout


# --- paths outside the run folder ----------------------------------------------

def bash(command):
    return {"type": "assistant", "message": {"content": [
        {"type": "tool_use", "name": "Bash", "input": {"command": command}}]}}


def test_outside_paths_clean_run():
    from run_authoring import outside_paths
    d = Path("/var/folders/ab/nbp_x/261208_run05")
    events = [bash(f"cd {d}; cat scenario.jsonc nbp_common.py"),
              bash("python3 niche_blueprint_nb.py --scenario scenario.jsonc --describe 2>/dev/null"),
              bash("cat >> notes.md <<'EOF'\nPD-1/TIM-3 up, -4 (gut) / -3 (tumour)...\nEOF"),
              {"type": "assistant", "message": {"content": [
                  {"type": "tool_use", "name": "Edit",
                   "input": {"file_path": f"/private{d}/niche_blueprint_nb.py"}}]}}]
    assert outside_paths(events, d) == []


def test_outside_paths_ignores_about_numbers_in_notes():
    # "~0.3" and "~30" mean "about"; they are not paths to the home folder
    from run_authoring import outside_paths
    d = Path("/var/folders/ab/nbp_x/261208_run05")
    events = [bash("cat >> notes.md <<'EOF'\nmean ~0.3 UMIs, ~30 cells, off by ~2-3x\nEOF")]
    assert outside_paths(events, d) == []


def test_outside_paths_flags_other_folders():
    from run_authoring import outside_paths
    d = Path("/var/folders/ab/nbp_x/261208_run05")
    events = [bash("ls .. && cat ../261208_run04/niche_blueprint_nb.py"),
              bash("cat ~/Downloads/nbp/toy_nbp_nb.py"),
              bash("ls /Users/someone/nbp_runs")]
    found = outside_paths(events, d)
    assert ".." in found
    assert "../261208_run04/niche_blueprint_nb.py" in found
    assert "~/Downloads/nbp/toy_nbp_nb.py" in found
    assert "/Users/someone/nbp_runs" in found


# --- the agent cannot look things up unless we allow it ----------------------

def test_prompt_promises_no_tool_the_run_may_not_have():
    # the prompt is the agent's only instruction, so it must not mention a tool
    # that the run can disallow; the runner appends the true state instead
    assert "web search" not in PROMPT.read_text().lower()


def test_prompt_text_states_whether_the_web_is_available():
    from run_authoring import prompt_text
    off = prompt_text(argparse.Namespace(model_variant="nb", allow_web=False))
    on = prompt_text(argparse.Namespace(model_variant="nb", allow_web=True))
    assert PROMPT.read_text().rstrip() in off and PROMPT.read_text().rstrip() in on
    assert "no web access" in off and "look nothing up" in off
    assert "has web access" in on
    assert "no expression data" in on


def test_run_folder_keeps_the_prompt_the_agent_was_given(repo, tmp_path, fake_claude):
    out = driver(repo, "--work-root", str(tmp_path / "runs"), "--claude-bin", str(fake_claude))
    assert out.returncode == 0, out.stderr
    d = next((tmp_path / "runs").glob("*/*_run01"))
    written = (d / "prompt.md").read_text()
    assert "## Looking things up" in written and "no web access" in written
    assert json.loads((d / "run.json").read_text())["changed_copies"] == []


def test_web_tools_are_off_by_default():
    from run_authoring import claude_command, WEB_TOOLS
    args = argparse.Namespace(claude_bin="claude", model="m", effort="high",
                              no_isolate=False, allow_web=False)
    cmd = claude_command(args, "prompt")
    assert "--disallowed-tools" in cmd
    for tool in WEB_TOOLS:
        assert tool in cmd

    args.allow_web = True
    assert "--disallowed-tools" not in claude_command(args, "prompt")


def test_run_json_records_whether_web_was_allowed(repo, tmp_path, fake_claude):
    out = driver(repo, "--work-root", str(tmp_path / "runs"), "--claude-bin", str(fake_claude))
    assert out.returncode == 0, out.stderr
    d = next((tmp_path / "runs").glob("*/*_run01"))
    assert json.loads((d / "run.json").read_text())["web_allowed"] is False
