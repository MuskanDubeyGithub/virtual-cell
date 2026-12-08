#!/usr/bin/env python3
"""Turn an agent transcript (logs/transcript.jsonl) into a readable step log.

    python show_transcript.py ~/nbp_runs/<cohort>/<run>            # writes <run>/logs/transcript.md
    python show_transcript.py ~/nbp_runs/<cohort>/<run> --print    # also prints it

One numbered step per tool call: what the agent said before it, what it ran
(or which file it read or wrote), and the start of what came back. Thinking is
shown when the transcript holds it; Claude Code in print mode (`claude -p`)
leaves it empty, so it is then marked as hidden.
"""

import argparse
import json
from pathlib import Path

MAX_INPUT_LINES = 25    # lines of a command shown
MAX_RESULT_LINES = 12   # lines of a tool result shown


def shorten(text: str, max_lines: int) -> str:
    lines = text.rstrip().splitlines()
    if len(lines) <= max_lines:
        return "\n".join(lines)
    return "\n".join(lines[:max_lines]) + f"\n... ({len(lines) - max_lines} more lines)"


def result_text(content) -> str:
    if isinstance(content, str):
        return content
    if isinstance(content, list):
        return "\n".join(b.get("text", "") for b in content if isinstance(b, dict))
    return json.dumps(content)


def describe_call(name: str, inp: dict) -> str:
    """One readable line (plus code block where useful) for a tool call."""
    if name == "Bash":
        return f"**Runs a command**\n\n```bash\n{shorten(inp.get('command', ''), MAX_INPUT_LINES)}\n```"
    if name == "Read":
        return f"**Reads** `{inp.get('file_path', '?')}`"
    if name in ("Write", "Edit"):
        body = inp.get("content") or inp.get("new_string") or ""
        return (f"**{'Writes' if name == 'Write' else 'Edits'}** `{inp.get('file_path', '?')}`"
                f"\n\n```\n{shorten(body, MAX_INPUT_LINES)}\n```")
    if name == "WebSearch":
        return f"**Searches the web** for: {inp.get('query', '?')}"
    if name == "WebFetch":
        return f"**Opens a web page**: {inp.get('url', '?')}"
    return f"**Uses {name}**\n\n```json\n{shorten(json.dumps(inp, indent=1), MAX_INPUT_LINES)}\n```"


def load_events(path: Path) -> list[dict]:
    events = []
    for line in path.read_text().splitlines():
        try:
            events.append(json.loads(line))
        except json.JSONDecodeError:
            continue
    return events


def render(events: list[dict], title: str = "Agent transcript") -> str:
    results = {}  # tool_use_id -> (text, is_error)
    for e in events:
        content = e.get("message", {}).get("content")
        if e.get("type") == "user" and isinstance(content, list):
            for b in content:
                if b.get("type") == "tool_result":
                    results[b.get("tool_use_id")] = (result_text(b.get("content")), b.get("is_error", False))

    out = [f"# {title}", ""]
    step, hidden_thinking = 0, 0
    pending_words = []  # what the agent said or thought since the last tool call
    final = None

    for e in events:
        kind = e.get("type")
        if kind == "system" and e.get("subtype") == "init":
            out.append(f"Model: {e.get('model', '?')}. Tools available: {', '.join(e.get('tools', []))}.\n")
        elif kind == "assistant":
            content = e.get("message", {}).get("content")
            if not isinstance(content, list):
                continue
            for b in content:
                t = b.get("type")
                if t == "thinking":
                    if b.get("thinking", "").strip():
                        pending_words.append("*Thinking:* " + b["thinking"].strip())
                    else:
                        hidden_thinking += 1
                        pending_words.append("*(thinks; the text is hidden in this mode)*")
                elif t == "text" and b.get("text", "").strip():
                    pending_words.append("*Says:* " + b["text"].strip())
                elif t == "tool_use":
                    step += 1
                    out.append(f"## Step {step}\n")
                    out.extend(w + "\n" for w in pending_words)
                    pending_words = []
                    out.append(describe_call(b.get("name", "?"), b.get("input", {})) + "\n")
                    text, is_error = results.get(b.get("id"), ("(no result recorded)", False))
                    label = "Result (error)" if is_error else "Result"
                    out.append(f"{label}:\n\n```\n{shorten(text, MAX_RESULT_LINES)}\n```\n")
        elif kind == "result":
            final = e

    if pending_words:
        out.append("## Final message\n")
        out.extend(w + "\n" for w in pending_words)
    if final:
        cost = final.get("total_cost_usd")
        out.append("---\n")
        out.append(f"Tool calls: {step}. Turns: {final.get('num_turns', '?')}. "
                   f"Cost: ${cost:.2f}." if isinstance(cost, (int, float)) else f"Tool calls: {step}.")
    if hidden_thinking:
        out.append(f"\nThe agent thought {hidden_thinking} times, but Claude Code in print mode "
                   "does not record the text. Its own explanations are in notes.md, if present.")
    return "\n".join(out) + "\n"


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("run_dir", type=Path)
    p.add_argument("--print", action="store_true", help="Also print the step log.")
    args = p.parse_args()
    run_dir = args.run_dir.expanduser()
    src = run_dir / "logs" / "transcript.jsonl"
    if not src.exists():
        p.error(f"no transcript at {src}")
    text = render(load_events(src), title=f"Agent transcript: {run_dir.name}")
    dst = run_dir / "logs" / "transcript.md"
    dst.write_text(text)
    if args.print:
        print(text)
    print(f"wrote {dst}")


if __name__ == "__main__":
    main()
