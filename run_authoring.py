#!/usr/bin/env python3
"""Run the authoring agent (Claude Code) on one scenario, one or more times.

Each run gets a fresh work directory OUTSIDE this repository, holding only
the template, the shared code, the scenario, the official gene list and the
prompt. The agent edits the template there; afterwards the run is checked
and summarised.

    python run_authoring.py --scenario scenarios/cd8_toy.jsonc \
        --model claude-opus-5-5 --effort high --runs 3

Replaces the paper's analysis/agent_edit_blueprint_claude.sh (Stage A only,
no refinement loop, no embedding step).
"""

import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from datetime import datetime
from pathlib import Path

REPO = Path(__file__).resolve().parent
TEMPLATES = {"nb": "niche_blueprint_nb.py"}
PROMPTS = {"nb": "prompts/agent_prompt_nbp_nb.md"}
SHARED = ["nbp_common.py", "nb_model.py", "scenario.py"]
BLUEPRINT_CLASSES = {"nb": ("nb_model", "NBBlueprint")}

# The final check runs the agent's blueprint with this repository's code, never with
# the copies in the run folder, which the agent could have changed.
FINAL_CHECK = """
import importlib, importlib.util, sys
repo, module_name, class_name, template = sys.argv[1:5]
sys.path.insert(0, repo)
blueprint_cls = getattr(importlib.import_module(module_name), class_name)
from nbp_common import run_cli
spec = importlib.util.spec_from_file_location("agent_blueprint", template)
agent = importlib.util.module_from_spec(spec)
spec.loader.exec_module(agent)
sys.argv = [template] + sys.argv[5:]
run_cli(agent.build_niche_blueprint, "Final check with the repository's code.", blueprint_cls)
"""

# Only absolute paths under these top folders count (so sed patterns such as
# s/old/new/ are not mistaken for paths); system folders like /usr are ignored
ALLOWED_OUTSIDE = ("/dev/null",)

sys.path.insert(0, str(REPO))
from show_transcript import load_events, render  # noqa: E402
from nbp_common import check_static, default_gene_list  # noqa: E402
from scenario import load_scenario  # noqa: E402


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def slug(text: str) -> str:
    return "".join(c if c.isalnum() else "_" for c in text)


# The agent is meant to write from what it knows, not from what it can look up.
# Reading a paper during the run can also mean reading the paper a scored dataset
# comes from, which would make the score partly a memory of the answer.
WEB_TOOLS = ["WebSearch", "WebFetch"]

# The prompt is the agent's only instruction, so it must not promise a tool the
# run does not have. This line is appended to it and written into the run folder.
WEB_NOTE = {False: ("This run has no web access, so look nothing up: write the "
                    "blueprint from what you already know."),
            True: ("This run has web access. You may look things up, but use no "
                   "expression data from any source.")}


def prompt_text(args) -> str:
    """The prompt as the agent receives it, including the note on web access."""
    base = (REPO / PROMPTS[args.model_variant]).read_text().rstrip()
    return f"{base}\n\n## Looking things up\n\n{WEB_NOTE[bool(args.allow_web)]}\n"


def claude_command(args, prompt: str) -> list[str]:
    cmd = [args.claude_bin, "-p", prompt,
           "--model", args.model,
           "--effort", args.effort,
           "--dangerously-skip-permissions",  # no one is there to approve edits
           "--output-format", "stream-json", "--verbose"]  # full transcript, one event per line
    if not args.no_isolate:
        cmd += ["--safe-mode", "--strict-mcp-config"]  # no CLAUDE.md, skills, plugins, MCP
    if not args.allow_web:
        cmd += ["--disallowed-tools", *WEB_TOOLS]
    return cmd


def prepare(args, scenario_path: Path, scenario: dict, run_dir: Path, prompt: str) -> None:
    """Copy exactly what the agent may see into a fresh run directory."""
    (run_dir / "logs").mkdir(parents=True)
    shutil.copy(REPO / TEMPLATES[args.model_variant], run_dir / TEMPLATES[args.model_variant])
    for name in SHARED:
        shutil.copy(REPO / name, run_dir / name)
    shutil.copy(scenario_path, run_dir / "scenario.jsonc")
    (run_dir / "prompt.md").write_text(prompt)   # exactly what the agent was given
    gene_list = default_gene_list(scenario["species"])
    (run_dir / "gene_lists").mkdir()
    shutil.copy(gene_list, run_dir / "gene_lists" / gene_list.name)


def read_transcript(path: Path) -> dict:
    """Cost, turns and every web search or fetch, from the stream-json transcript."""
    record = {"web_searches": [], "web_fetches": []}
    try:
        lines = path.read_text().splitlines()
    except OSError:
        return record
    for line in lines:
        try:
            event = json.loads(line)
        except json.JSONDecodeError:
            continue
        if event.get("type") == "result":
            for key in ("total_cost_usd", "num_turns", "duration_ms", "usage", "is_error"):
                if key in event:
                    record[key] = event[key]
        message = event.get("message")
        if event.get("type") == "assistant" and isinstance(message, dict):
            for item in message.get("content") or []:
                if isinstance(item, dict) and item.get("type") == "tool_use":
                    tool_input = item.get("input") or {}
                    if item.get("name") == "WebSearch":
                        record["web_searches"].append(tool_input.get("query"))
                    elif item.get("name") == "WebFetch":
                        record["web_fetches"].append(tool_input.get("url"))
    return record


def changed_copies(args, scenario_path: Path, scenario: dict, run_dir: Path,
                   prompt: str) -> list[str]:
    """Copied files that differ from their originals after the agent worked."""
    originals = {name: REPO / name for name in SHARED}
    originals["scenario.jsonc"] = scenario_path
    gene_list = default_gene_list(scenario["species"])
    originals[f"gene_lists/{gene_list.name}"] = gene_list
    changed = [name for name, original in originals.items()
               if not (run_dir / name).exists() or sha256(run_dir / name) != sha256(original)]
    written = run_dir / "prompt.md"
    if not written.exists() or written.read_text() != prompt:
        changed.append("prompt.md")
    return sorted(changed)


def outside_paths(events: list[dict], agent_dir: Path) -> list[str]:
    """Paths in the agent's tool calls that point outside its own folder.

    Recorded for a person to look at, never a reason to fail a run: a path can
    be harmless (a system tool) or a sign the agent looked where it should not.
    """
    inside = {str(agent_dir)}
    inside.add(str(agent_dir).removeprefix("/private"))   # macOS shows /var and /private/var
    inside.add("/private" + str(agent_dir))
    found = set()
    for e in events:
        content = e.get("message", {}).get("content")
        if e.get("type") != "assistant" or not isinstance(content, list):
            continue
        for b in content:
            if not isinstance(b, dict) or b.get("type") != "tool_use":
                continue
            inp = b.get("input") or {}
            text = " ".join(str(inp.get(k, "")) for k in ("command", "file_path", "path", "pattern"))
            found.update(re.findall(r"(?:~|\$HOME)(?:/[\w.\-]*)+|(?:~|\$HOME)(?=\s|$)", text))
            found.update(re.findall(r"(?<![\w.])\.\./[\w/.\-]*|(?<![\w.])\.\.(?=\s|$)", text))
            for path in re.findall(r"(?<![\w.~/])/(?:Users|home|private|var|tmp|Volumes|mnt|root)"
                                   r"(?:/[\w.\-]+)*/?", text):
                if not any(path.startswith(p) for p in inside) and not path.startswith(ALLOWED_OUTSIDE):
                    found.add(path)
    return sorted(found)


def finish(args, run_dir: Path, proc, started: float, scenario_path: Path,
           scenario: dict, agent_dir: Path, prompt: str) -> dict:
    """After the agent: static check, all checks with summary and parameter table, cost."""
    template = TEMPLATES[args.model_variant]
    record = {"agent_returncode": proc.returncode,
              "wall_clock_s": round(time.time() - started, 1)}

    try:
        check_static(REPO / template, run_dir / template)
        record["static_check"] = "passed"
    except Exception as e:  # noqa: BLE001 (record every failure, do not stop other runs)
        record["static_check"] = f"failed: {e}"

    # the copies the agent got must be unchanged; the checks use the originals anyway
    record["changed_copies"] = changed_copies(args, scenario_path, scenario, run_dir, prompt)
    module_name, class_name = BLUEPRINT_CLASSES[args.model_variant]
    checks = subprocess.run(
        [sys.executable, "-c", FINAL_CHECK, str(REPO), module_name, class_name, template,
         "--scenario", str(scenario_path), "--describe", "--check-params",
         "--summary", "summary.json", "--param-table", "params.csv"],
        cwd=run_dir, capture_output=True, text=True)
    (run_dir / "logs" / "checks.log").write_text(checks.stdout + checks.stderr)
    record["checks_passed"] = checks.returncode == 0

    transcript = run_dir / "logs" / "transcript.jsonl"
    record.update(read_transcript(transcript))
    events = load_events(transcript) if transcript.exists() else []
    (run_dir / "logs" / "transcript.md").write_text(
        render(events, title=f"Agent transcript: {run_dir.name}"))
    record["agent_folder"] = str(agent_dir)
    record["paths_outside_run_folder"] = outside_paths(events, agent_dir)

    notes = run_dir / "notes.md"
    text = notes.read_text() if notes.exists() else ""
    record["notes_sections"] = sum(1 for line in text.splitlines() if line.startswith("## Step"))
    return record


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--scenario", type=Path, required=True)
    p.add_argument("--model", required=True, help="Pinned Claude model id, e.g. claude-opus-5-5.")
    p.add_argument("--effort", required=True, choices=["low", "medium", "high", "xhigh", "max"])
    p.add_argument("--runs", type=int, default=1)
    p.add_argument("--model-variant", default="nb", choices=sorted(TEMPLATES))
    p.add_argument("--work-root", type=Path, default=Path.home() / "nbp_runs",
                   help="Where run directories go; must be outside this repository.")
    p.add_argument("--allow-web", action="store_true",
                   help="let the agent search the web (off by default, see WEB_TOOLS)")
    p.add_argument("--no-isolate", action="store_true",
                   help="Let local CLAUDE.md, skills, MCP and memory load (diagnostics only).")
    p.add_argument("--claude-bin", default="claude")
    p.add_argument("--dry-run", action="store_true",
                   help="Prepare the run directories and print the command, without running.")
    args = p.parse_args()

    work_root = args.work_root.expanduser().resolve()
    if work_root == REPO or REPO in work_root.parents:
        p.error("--work-root must be outside the repository, so the agent cannot read it")
    scenario_path = args.scenario.resolve()
    scenario = load_scenario(scenario_path)  # stop early on a broken scenario
    if not default_gene_list(scenario["species"]).exists():
        p.error(f"missing {default_gene_list(scenario['species'])}; see gene_lists/README.txt")

    cohort = work_root / (f"{scenario_path.stem.split('.')[0]}_{args.model_variant}_"
                          f"{slug(args.model)}_{args.effort}"
                          + ("_userctx" if args.no_isolate else ""))
    cohort.mkdir(parents=True, exist_ok=True)
    date = datetime.now().strftime("%y%m%d")
    taken = [int(d.name.split("run")[-1][:2]) for d in cohort.glob("*_run[0-9][0-9]*")]
    first = max(taken, default=0) + 1

    prompt = prompt_text(args)
    env = dict(os.environ)
    if not args.no_isolate:
        env["CLAUDE_CODE_DISABLE_AUTO_MEMORY"] = "1"

    procs = []
    for i in range(args.runs):
        run_dir = cohort / f"{date}_run{first + i:02d}"
        # the agent works in a fresh temporary folder with no other runs beside it;
        # the folder moves into the cohort once the agent is done
        agent_dir = Path(tempfile.mkdtemp(prefix="nbp_")) / run_dir.name
        prepare(args, scenario_path, scenario, agent_dir, prompt)
        meta = {
            "run": run_dir.name, "scenario": str(scenario_path), "model": args.model,
            "effort": args.effort, "model_variant": args.model_variant,
            "isolated": not args.no_isolate, "web_allowed": bool(args.allow_web),
            "started": datetime.now().isoformat(),
            "template_sha256": sha256(REPO / TEMPLATES[args.model_variant]),
            "prompt_sha256": sha256(REPO / PROMPTS[args.model_variant]),
        }
        # kept beside the run folder while the agent works, so the agent cannot read it
        pending = cohort / f"{run_dir.name}.pending.json"
        pending.write_text(json.dumps(meta, indent=2) + "\n")
        cmd = claude_command(args, prompt)
        if args.dry_run:
            shutil.move(str(agent_dir), str(run_dir))
            agent_dir.parent.rmdir()
            pending.rename(run_dir / "run.json")
            print(f"[dry run] {run_dir}\n  {' '.join(cmd[:2])} <prompt.md> {' '.join(cmd[3:])}")
            continue
        # also kept beside the run folder while the agent works, then moved into logs/
        out = open(cohort / f"{run_dir.name}.transcript.pending.jsonl", "w")
        err = open(cohort / f"{run_dir.name}.stderr.pending.log", "w")
        proc = subprocess.Popen(cmd, cwd=agent_dir, env=env, stdin=subprocess.DEVNULL,
                                stdout=out, stderr=err)
        procs.append((run_dir, agent_dir, proc, time.time(), meta, out, err))
        print(f"started {run_dir.name}")

    for run_dir, agent_dir, proc, started, meta, out, err in procs:
        proc.wait()
        out.close()
        err.close()
        shutil.move(str(agent_dir), str(run_dir))
        shutil.rmtree(agent_dir.parent, ignore_errors=True)
        Path(out.name).rename(run_dir / "logs" / "transcript.jsonl")
        Path(err.name).rename(run_dir / "logs" / "agent_stderr.log")
        meta.update(finish(args, run_dir, proc, started, scenario_path, scenario,
                           agent_dir, prompt))
        (run_dir / "run.json").write_text(json.dumps(meta, indent=2) + "\n")
        (cohort / f"{run_dir.name}.pending.json").unlink(missing_ok=True)
        print(f"{run_dir.name}: agent rc={proc.returncode}, "
              f"static={meta['static_check']}, checks_passed={meta['checks_passed']}")
        if meta["changed_copies"]:
            print(f"  WARNING: the agent changed its copies of {meta['changed_copies']}")
        if meta["paths_outside_run_folder"]:
            print(f"  look at: paths outside the run folder {meta['paths_outside_run_folder']}")

    print(f"\nRuns are in {cohort}")


if __name__ == "__main__":
    main()
