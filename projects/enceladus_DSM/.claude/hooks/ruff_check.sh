#!/usr/bin/env bash
# PostToolUse hook (Write|Edit): run ruff on a Python file Claude just wrote
# or edited in this project, and hand any findings back to Claude as context.
# Report only: never changes the file, never blocks. Config: ruff.toml.
# Copied from lunar_regolith_DSM/.claude/hooks/ruff_check.sh (2026-12-03).
ROOT="${CLAUDE_PROJECT_DIR:?}"
f=$(jq -r '.tool_input.file_path // .tool_response.filePath // empty')
case "$f" in "$ROOT"/*.py) ;; *) exit 0 ;; esac
[ -f "$f" ] || exit 0
RUFF="$ROOT/venv_enceladus/bin/ruff"
if [ ! -x "$RUFF" ]; then
  jq -n --arg r "$RUFF" '{hookSpecificOutput: {hookEventName: "PostToolUse",
    additionalContext: ("ruff lint skipped: " + $r + " not found")}}'
  exit 0
fi
out=$("$RUFF" check --quiet --force-exclude --output-format concise "$f" 2>&1) && exit 0
jq -n --arg o "$out" '{hookSpecificOutput: {hookEventName: "PostToolUse",
  additionalContext: ("ruff (report only) on the file just edited:\n" + $o)}}'
exit 0
