"""Cross-platform task runner (standard library only): ``python tasks.py <task>``.

The Makefile delegates here, so ``make test`` and ``python tasks.py test`` are the
same thing; Windows machines without ``make`` or ``bash`` use this file directly.
Run ``python tasks.py --list`` for the available tasks.
"""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
from collections.abc import Callable
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CHECKED_PATHS = ["src", "tests", "scripts", "dashboard", "tasks.py"]


def venv_python() -> Path:
    """Interpreter of the project environment (POSIX or Windows layout)."""
    for candidate in [ROOT / ".venv/Scripts/python.exe", ROOT / ".venv/bin/python"]:
        if candidate.exists():
            return candidate
    return Path(sys.executable)


def environment() -> dict[str, str]:
    """Project-local caches and deterministic CPU settings, mirroring scripts/environment.sh."""
    env = dict(os.environ)
    cache = Path(env.setdefault("XDG_CACHE_HOME", str(ROOT / ".cache")))
    env.setdefault("XDG_CONFIG_HOME", str(ROOT / ".config"))
    env.setdefault("MPLCONFIGDIR", str(cache / "matplotlib"))
    env.setdefault("UV_CACHE_DIR", str(cache / "uv"))
    env.setdefault("MPLBACKEND", "Agg")
    env["JAX_PLATFORMS"] = "cpu"
    env["PYTHONUTF8"] = "1"
    for key in ["XDG_CACHE_HOME", "XDG_CONFIG_HOME", "MPLCONFIGDIR"]:
        Path(env[key]).mkdir(parents=True, exist_ok=True)
    return env


def run(*arguments: str, python: bool = True) -> None:
    """Run a command from the repository root and stop on the first failure."""
    command = [str(venv_python()), *arguments] if python else list(arguments)
    print("+", " ".join(command), flush=True)
    subprocess.run(command, cwd=ROOT, env=environment(), check=True)


def install() -> None:
    """Create .venv from the frozen lockfile (requires uv on PATH)."""
    uv = shutil.which("uv")
    if uv is None:
        raise SystemExit("uv not found; install uv 0.13.x (see docs/installation.md)")
    run(uv, "sync", "--frozen", "--all-extras", python=False)
    run(uv, "pip", "check", "--python", str(venv_python()), python=False)


def lint() -> None:
    """Ruff lint, Ruff format check and mypy (strict on the numerical core)."""
    run("-m", "ruff", "check", *CHECKED_PATHS)
    run("-m", "ruff", "format", "--check", *CHECKED_PATHS)
    run("-m", "mypy", "src")


def test() -> None:
    """Full test suite with coverage report."""
    run("-m", "pytest", "-q", "--cov", "--cov-report=term", "--cov-report=xml:results/coverage.xml")


def check() -> None:
    """Lint, type-check and test."""
    lint()
    test()


def data() -> None:
    """Fetch the small pinned public inputs and extract the OSP benchmark."""
    run("scripts/fetch_public_data.py")
    run("scripts/extract_osp_7e3.py")


def baseline() -> None:
    """One-compartment reference CLI run."""
    run("-m", "inflammappbpk", "baseline", "--route", "iv", "--dose-nmol", "100", "--hours", "48")


def whole() -> None:
    """Whole-body exploratory CLI run."""
    run("-m", "inflammappbpk", "whole")


def analysis() -> None:
    """Calibration, Bayesian, sensitivity and synthetic experiments (several minutes)."""
    data()
    run("scripts/run_chunk3.py")


def examples() -> None:
    """Reference whole-body simulations."""
    run("scripts/run_reference_simulations.py")


def figures() -> None:
    """Regenerate figure sets."""
    analysis()
    examples()
    run("scripts/generate_figures.py")


def report() -> None:
    """Regenerate figures and the Markdown/HTML/JSON report."""
    figures()
    run("scripts/build_report.py")


def platform() -> None:
    """Systemic-to-tissue platform: fit, external screen, surrogate and five-step audit."""
    run("scripts/reproduce_systemic_platform.py")


def asuc() -> None:
    """ASUC infliximab clearance study experiments (synthetic), if the module is present."""
    runner = ROOT / "scripts/run_asuc.py"
    if runner.exists():
        run("scripts/run_asuc.py")
    else:
        print("ASUC study module not present; skipped")


def reproduce() -> None:
    """Regenerate every recorded result, then run all checks."""
    baseline()
    whole()
    report()
    platform()
    asuc()
    check()


def dashboard() -> None:
    """Start the Streamlit dashboard on http://127.0.0.1:8501 (loopback only)."""
    run(
        "-m",
        "streamlit",
        "run",
        "dashboard/app.py",
        "--server.address=127.0.0.1",
        "--server.port=8501",
    )


def dashboard_smoke() -> None:
    """Dashboard page tests only."""
    run("-m", "pytest", "-q", "tests/test_dashboard.py")


def audit_dashboard() -> None:
    """Dashboard data-readiness audit."""
    run("scripts/audit_dashboard.py")


TASKS: dict[str, Callable[[], None]] = {
    "install": install,
    "lint": lint,
    "test": test,
    "check": check,
    "data": data,
    "baseline": baseline,
    "whole": whole,
    "analysis": analysis,
    "examples": examples,
    "figures": figures,
    "report": report,
    "platform": platform,
    "asuc": asuc,
    "reproduce": reproduce,
    "dashboard": dashboard,
    "dashboard-smoke": dashboard_smoke,
    "audit-dashboard": audit_dashboard,
}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("task", nargs="?", choices=sorted(TASKS))
    parser.add_argument("--list", action="store_true", help="list tasks and exit")
    arguments = parser.parse_args()
    if arguments.list or arguments.task is None:
        for name in sorted(TASKS):
            print(f"{name:16s} {(TASKS[name].__doc__ or '').strip()}")
        return
    try:
        TASKS[arguments.task]()
    except subprocess.CalledProcessError as error:
        raise SystemExit(error.returncode) from None


if __name__ == "__main__":
    main()
