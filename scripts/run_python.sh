#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.."
source scripts/environment.sh
# POSIX environments use .venv/bin; Windows (Git Bash) uses .venv/Scripts.
if [[ -x .venv/bin/python ]]; then
  exec .venv/bin/python "$@"
fi
exec .venv/Scripts/python.exe "$@"
