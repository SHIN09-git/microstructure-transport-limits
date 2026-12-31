"""Replay the inverse problem from a clean checkout, with assertions enabled."""

import argparse
import os
import platform
import subprocess
import sys
from importlib.metadata import version
from pathlib import Path
from time import perf_counter

HERE = Path(__file__).resolve().parent
# The first two sets are deliberately run without site-packages.
SMOKE = (
    "four_paths.py",
    "local_windows.py",
    "tetra_ray.py",
    "known.py 10000 0.006",
    "readout.py --errors 1",
    "build_explorer.py",
)
STANDARD = (
    "triple.py --full",
    "local_windows.py --full",
    "tetra_ray.py --full",
    "optimal_ray.py",
    "verify_contacts.py",
    "spot.py",
    "fibres.py",
    "verify_fibres.py",
    "circles.py",
    "same_pairs.py",
    "conditioned.py",
    "four_paths.py",
    "edge_limit.py",
    "edge_trial.py",
    "flag_current.py",
    "flag_potential.py",
    "finite_y.py",
    "check_field.py",
    "universal.py",
    "quartet_ray.py",
    "registered_ray.py",
    "known.py 10000 0.006",
    "finite_pairs.py",
    "finite_min.py",
    "minimum_ranks.py",
    "cubical.py",
    "short_three.py",
    "fourth.py",
    "quartic_values.py",
    "triple_size.py",
    "readout.py --errors 1 --missing 1",
    "readout.py --layout surface --errors 1",
    "readout.py --layout layer --x 2",
    "check_readout.py",
    "build_explorer.py",
)
SCIENTIFIC = (
    "weak_windows.py",
    "strong_windows.py",
    "fit_vertex.py",
    "tilted.py",
    "check_known.py",
    "free_axis.py",
    "slab_screen.py",
    "minimax11.py",
    "quartet_bound.py",
    "registered_bound.py",
    "next_ranks.py",
    "tetra.py",
    "anti_census.py",
    "unique_triplet.py",
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    depth = parser.add_mutually_exclusive_group()
    depth.add_argument(
        "--standard", action="store_true", help="all standard-library audits"
    )
    depth.add_argument(
        "--full",
        action="store_true",
        help="also replay the numerical certificates and enumerations",
    )
    args = parser.parse_args()
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
        raise RuntimeError("keep assertions enabled")
    started = perf_counter()
    print(
        "Python",
        platform.python_version(),
        platform.system(),
        platform.machine(),
        flush=True,
    )
    env = {
        **os.environ,
        "PYTHONUTF8": "1",
        "OMP_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1",
    }
    env.pop("PYTHONPATH", None)
    checks = []
    if args.full:
        for package in ("numpy", "scipy", "numba"):
            print(package, version(package), flush=True)
        checks.append((HERE.parent, "-m unittest test_weak_series -v", False))
        checks.extend((HERE, command, False) for command in SCIENTIFIC)
    checks.extend(
        (HERE, command, True)
        for command in (STANDARD if args.standard or args.full else SMOKE)
    )
    for i, (cwd, command, std) in enumerate(checks, 1):
        flags = ["-B", "-u"] + (["-S"] if std else [])
        t = perf_counter()
        local = env.copy()
        if command == "weak_windows.py":
            local["OPENBLAS_NUM_THREADS"] = "3"
        print(
            f"\n[{i}/{len(checks)}] {cwd.name} > python {' '.join(flags)} {command}",
            flush=True,
        )
        subprocess.run(
            [sys.executable, *flags, *command.split()], cwd=cwd, env=local, check=True
        )
        print(f"PASS {command} ({perf_counter() - t:.2f} s)", flush=True)
    print(
        f"PASS all {len(checks)} processes ({perf_counter() - started:.2f} s)",
        flush=True,
    )


if __name__ == "__main__":
    main()
