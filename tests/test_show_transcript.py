"""Tests for the readable step log (show_transcript.py)."""

import json
import subprocess
import sys
from pathlib import Path

from show_transcript import render, shorten

ROOT = Path(__file__).parent.parent


def ev(kind, *blocks, **extra):
    return {"type": kind, "message": {"content": list(blocks)}, **extra}


EVENTS = [
    {"type": "system", "subtype": "init", "model": "test-model", "tools": ["Bash", "Read"]},
    ev("assistant", {"type": "thinking", "thinking": ""},
       {"type": "tool_use", "id": "t1", "name": "Bash", "input": {"command": "ls"}}),
    ev("user", {"type": "tool_result", "tool_use_id": "t1", "content": "scenario.jsonc"}),
    ev("assistant", {"type": "thinking", "thinking": "The check says the symbol is wrong."},
       {"type": "text", "text": "Fixing the symbol."},
       {"type": "tool_use", "id": "t2", "name": "Read", "input": {"file_path": "nb_model.py"}}),
    ev("user", {"type": "tool_result", "tool_use_id": "t2", "is_error": True,
                "content": [{"type": "text", "text": "Exit code 1"}]}),
    ev("assistant", {"type": "text", "text": "Done."}),
    {"type": "result", "total_cost_usd": 0.5, "num_turns": 3},
]


def test_one_step_per_tool_call():
    text = render(EVENTS)
    assert "## Step 1" in text and "## Step 2" in text and "## Step 3" not in text
    assert "**Runs a command**" in text and "**Reads** `nb_model.py`" in text


def test_results_are_matched_to_their_call():
    text = render(EVENTS)
    step1 = text.split("## Step 2")[0]
    assert "scenario.jsonc" in step1
    assert "Result (error)" in text.split("## Step 2")[1]


def test_thinking_shown_when_present_and_marked_when_hidden():
    text = render(EVENTS)
    assert "*Thinking:* The check says the symbol is wrong." in text
    assert "text is hidden" in text
    assert "thought 1 times" in text


def test_words_before_a_call_and_final_message():
    text = render(EVENTS)
    assert text.index("Fixing the symbol.") < text.index("**Reads**")
    assert "## Final message" in text and "Done." in text
    assert "Cost: $0.50" in text and "Model: test-model" in text


def test_long_output_is_shortened():
    s = shorten("\n".join(str(i) for i in range(100)), 5)
    assert s.splitlines()[:5] == ["0", "1", "2", "3", "4"]
    assert "95 more lines" in s


def test_cli_writes_transcript_md(tmp_path):
    (tmp_path / "logs").mkdir()
    (tmp_path / "logs" / "transcript.jsonl").write_text(
        "\n".join(json.dumps(e) for e in EVENTS) + "\nnot json\n")
    out = subprocess.run([sys.executable, str(ROOT / "show_transcript.py"), str(tmp_path)],
                         capture_output=True, text=True)
    assert out.returncode == 0, out.stderr
    assert "## Step 2" in (tmp_path / "logs" / "transcript.md").read_text()
