#!/usr/bin/env python3
"""Offline cross-checks for all three notes. Standard library, Python 3.10+.
Runs scripts serially with assertions enabled. Does not edit input files.
"""
from pathlib import Path
import subprocess
import sys
import os

ROOT = Path(__file__).resolve().parent


def run(path, *args):
    script = ROOT / path
    environ = os.environ.copy()
    environ.pop("PYTHONOPTIMIZE", None)
    result = subprocess.run([sys.executable, "-E", "-S", "-B", str(script), *args],
                            cwd=script.parent, env=environ, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if result.returncode:
        print(result.stdout)
        raise SystemExit(f"{path} failed: {result.returncode}")
    print(f"\n[{path}]", flush=True)
    print(result.stdout.strip(), flush=True)
    return result.stdout.strip()


def main():
    if sys.version_info < (3, 10):
        raise SystemExit("Use Python 3.10 or later.")
    run("01-penney/verify_rotation.py")
    run("01-penney/audit_rotation.py")
    run("02-set-unions/check487716.py")
    runs = run("03-chess/verify.py")
    if len(runs.splitlines()) != 7 or not all(row.endswith(" OK") for row in runs.splitlines()):
        raise SystemExit("Expected 7 validated boards.")
    if sum(int(row.split()[-2]) for row in runs.splitlines()) != 2396:
        raise SystemExit("Directed-edge total inconsistent.")
    print("\nPASS. All three finite verification suites completed.")


if __name__ == "__main__":
    main()
