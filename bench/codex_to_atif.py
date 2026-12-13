#!/usr/bin/env python3
"""Convert a Codex CLI event stream (`agent/codex.txt`) into an ATIF trajectory.

Harbor normally writes `/logs/agent/trajectory.json`.  A trial that was cut off
during collection can leave only `codex.txt`; without this conversion the
verifier would see no evidence and fail the `trajectory_present` gate.

Usage:
    python3 bench/codex_to_atif.py <codex.txt> <trajectory.json>
"""
from __future__ import annotations

import json
import sys
from pathlib import Path


def convert(codex_path: Path) -> dict:
    steps: list[dict] = []
    # item_id -> step index, so started/completed pairs collapse into one step
    pending: dict[str, int] = {}

    def new_step(source: str, message: str = "") -> int:
        steps.append({"source": source, "message": message, "tool_calls": [], "observation": {"results": []}})
        return len(steps) - 1

    for line in codex_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        line = line.strip()
        if not line:
            continue
        try:
            row = json.loads(line)
        except ValueError:
            continue
        if not isinstance(row, dict):
            continue
        kind = row.get("type") or ""
        item = row.get("item") or {}
        if not isinstance(item, dict):
            continue
        item_id = str(item.get("id") or "")
        item_type = item.get("type") or ""

        if item_type == "reasoning":
            text = item.get("text") or ""
            if text.strip():
                new_step("agent", text)
        elif item_type == "agent_message":
            text = item.get("text") or ""
            if text.strip():
                new_step("agent", text)
        elif item_type == "command_execution":
            if kind.endswith("started"):
                idx = new_step("agent")
                pending[item_id] = idx
            else:
                idx = pending.get(item_id)
                if idx is None:
                    idx = new_step("agent")
                    pending[item_id] = idx
            command = item.get("command") or ""
            if not steps[idx]["tool_calls"]:
                steps[idx]["tool_calls"].append({
                    "function_name": "shell",
                    "arguments": {"command": command},
                })
            output = item.get("aggregated_output")
            if output:
                steps[idx]["observation"]["results"].append({
                    "source_call_id": item_id,
                    "content": output,
                })
    return {
        "steps": steps,
        "schema": "atif",
        "source": "codex.txt",
        "converted_from": str(codex_path),
    }


def main() -> int:
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    src, dst = Path(sys.argv[1]), Path(sys.argv[2])
    data = convert(src)
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text(json.dumps(data, ensure_ascii=False), encoding="utf-8")
    print(json.dumps({"out": str(dst), "steps": len(data["steps"])}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
