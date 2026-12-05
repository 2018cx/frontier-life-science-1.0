#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
ENV_FILE="${ENV_FILE:-.env}"
if [[ ! -f "$ENV_FILE" ]]; then
  echo "missing $ENV_FILE: put OPENAI_API_KEY and JUDGE_API_KEY in it" >&2
  exit 1
fi
exec harbor run -c bench/codex-step5.job.yaml --env-file "$ENV_FILE" -y "$@"
