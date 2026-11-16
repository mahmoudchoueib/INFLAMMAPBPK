#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.."
source scripts/environment.sh
if command -v uv >/dev/null 2>&1; then
  _inflammappbpk_uv="$(command -v uv)"
else
  python3.12 -m venv .bootstrap
  if [[ -x .bootstrap/bin/python ]]; then _bootstrap=.bootstrap/bin; else _bootstrap=.bootstrap/Scripts; fi
  "$_bootstrap/python" -m pip install uv==0.13.5
  _inflammappbpk_uv="$PWD/$_bootstrap/uv"
fi
"$_inflammappbpk_uv" sync --frozen --all-extras
if [[ -x .venv/bin/python ]]; then _venv_python=.venv/bin/python; else _venv_python=.venv/Scripts/python.exe; fi
"$_inflammappbpk_uv" pip check --python "$_venv_python"
