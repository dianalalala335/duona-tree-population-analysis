#!/usr/bin/env python3
"""Run all analyses from the repository root."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parent


def run(script: str, *arguments: str) -> None:
    command = [sys.executable, str(ROOT / "analysis" / script), *arguments]
    subprocess.run(command, cwd=ROOT, check=True)


def main() -> None:
    run("population_summaries.py")
    run("weibull_dbh_analysis.py")
    run("validate_outputs.py")


if __name__ == "__main__":
    main()
