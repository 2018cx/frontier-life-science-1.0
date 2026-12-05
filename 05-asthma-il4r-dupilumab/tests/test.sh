#!/bin/bash
set -euo pipefail
export PYTHONPATH="/tests:${PYTHONPATH:-}"
python -m pip install --quiet --disable-pip-version-check "harbor-rewardkit==0.2.4"
rewardkit /tests
