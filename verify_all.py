#!/usr/bin/env python3
"""Run the offline verification suites with assertions enabled (Python 3.10+)."""
import argparse
import difflib
import os
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent


def check_output(output, record):
    """Check detailed intermediate counts, not just the final success message."""
    original = (ROOT / record).read_text(encoding="utf-8").splitlines()
    actual = output.splitlines()
    if original != actual:
        delta = difflib.unified_diff(original, actual, record, "new output", lineterm="")
        raise SystemExit("\n".join(delta))


def run(path, *args, record=None):
    script = ROOT / path
    print(f"\n[{' '.join((path, *args))}]", flush=True)
    result = subprocess.run([sys.executable, "-E", "-S", "-B", str(script), *args],
                            cwd=script.parent, text=True, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT)
    print(result.stdout.strip(), flush=True)
    if result.returncode:
        raise SystemExit(f"{path} failed: {result.returncode}")
    if record:
        check_output(result.stdout, record)
    return result.stdout.strip()


def check_cubes():
    """Compile without external dependencies and compare every per-side count."""
    cxx = os.environ.get("CXX", "c++")
    with tempfile.TemporaryDirectory(prefix="slabs-") as tmp:
        for name, record in (("cycles", "cycles.txt"), ("verify", "sections.txt")):
            source = ROOT / "04-cubes" / (name + ".cpp")
            binary = Path(tmp) / name
            print(f"\n[04-cubes/{source.name}]", flush=True)
            subprocess.run([cxx, "-std=c++17", "-O3", str(source), "-o", str(binary)],
                           check=True)
            result = subprocess.run([str(binary)], capture_output=True, text=True)
            if result.returncode:
                raise SystemExit(result.stdout + result.stderr + f"exit {result.returncode}")
            check_output(result.stdout, "04-cubes/" + record)
            print(f"PASS. All lines match 04-cubes/{record}.", flush=True)


def check_magic():
    """Generate the complete lines, then use them directly as exact-cover input."""
    folder = ROOT / "10-magic"
    cxx = os.environ.get("CXX", "c++")
    print("\n[10-magic, C++17]", flush=True)
    with tempfile.TemporaryDirectory(prefix="magic-") as tmp:
        binaries = {}
        for name in ("lines", "partitions", "obstructions"):
            binary = Path(tmp) / name
            subprocess.run([cxx, "-std=c++17", "-O3", "-pthread", str(folder / (name + ".cpp")),
                            "-o", str(binary)], check=True)
            binaries[name] = str(binary)
        for n, expected in enumerate((2, 7, 67, 384, 2128, 10444, 53998, 208606), 3):
            rows = subprocess.check_output([binaries["lines"], str(n)], text=True)
            if len(rows.splitlines()) != expected:
                raise SystemExit(f"Incorrect line count for order {n}.")
            if n <= 8:
                actual = subprocess.check_output([binaries["partitions"], str(n)],
                                                 input=rows, text=True).strip()
                count = (0, 0, 0, 1, 8, 24)[n-3]
                if actual != f"n={n} lines={expected} partitions={count} orthogonal_pairs=0":
                    raise SystemExit(actual)
                print(actual, flush=True)
            elif n == 10:
                result = subprocess.check_output([binaries["obstructions"]],
                                                 input=rows, text=True)
                check_output(result, "10-magic/obstructions.txt")
        print("PASS. Counts for orders 3 to 10 and all ten restricted searches agree.",
              flush=True)


def check_subsets():
    """Enumerate the candidate move sets in the subtraction-game certificate."""
    source = ROOT / "07-subtraction" / "verify_subsets.cpp"
    cxx = os.environ.get("CXX", "c++")
    print("\n[07-subtraction/verify_subsets.cpp]", flush=True)
    with tempfile.TemporaryDirectory(prefix="subtraction-") as tmp:
        binary = Path(tmp) / "verify_subsets"
        subprocess.run([cxx, "-std=c++17", "-O3", str(source), "-o", str(binary)],
                       check=True)
        result = subprocess.check_output([str(binary)], text=True)
        check_output(result, "07-subtraction/subsets.txt")
        print(result.strip(), flush=True)


def check_balanced():
    folder = ROOT / "12-leaf-deletion"
    cxx = os.environ.get("CXX", "c++")
    print("\n[12-leaf-deletion/verify_balanced.cpp]", flush=True)
    with tempfile.TemporaryDirectory(prefix="balanced-") as tmp:
        binary = Path(tmp) / "verify_balanced"
        subprocess.run([cxx, "-std=c++17", "-O3", str(folder / "verify_balanced.cpp"),
                        "-o", str(binary)], check=True)
        result = subprocess.check_output([str(binary)], text=True)
        check_output(result, "12-leaf-deletion/balanced.txt")
        print(result.splitlines()[-1], flush=True)


def check_powers_direct():
    """Recompute the three-run lower bound without a convex hull."""
    folder = ROOT / "12-leaf-deletion"
    cxx = os.environ.get("CXX", "c++")
    print("\n[12-leaf-deletion/check_powers_direct.cpp]", flush=True)
    with tempfile.TemporaryDirectory(prefix="leaf-powers-") as tmp:
        binary = Path(tmp) / "check_powers_direct"
        subprocess.run([cxx, "-std=c++17", "-O3", str(folder / "check_powers_direct.cpp"),
                        "-o", str(binary)], check=True)
        result = subprocess.check_output([str(binary)], text=True)
        check_output(result, "12-leaf-deletion/check_powers_direct.txt")
        print(result.strip(), flush=True)


def check_chains():
    """Certify the entropy bounds using outward-rounded binary64 intervals."""
    folder = ROOT / "05-entropy"
    cxx = os.environ.get("CXX", "c++")
    print("\n[05-entropy/verify_chains.cpp]", flush=True)
    with tempfile.TemporaryDirectory(prefix="chains-") as tmp:
        binary = Path(tmp) / "verify_chains"
        subprocess.run([cxx, "-std=c++17", "-O3", "-ffp-contract=off", "-fno-fast-math",
                        str(folder / "verify_chains.cpp"), "-o", str(binary)], check=True)
        result = subprocess.check_output([str(binary)], text=True)
        check_output(result, "05-entropy/chains.txt")
        print(result.strip(), flush=True)


def check_multiplicities(exact=False):
    """Check grouped Bernoulli entropy, optionally including both GMP certificates."""
    folder = ROOT / "05-entropy"
    cxx = os.environ.get("CXX", "c++")
    records = {
        "two_weights": "two-weight-checks",
        "many_repetitions": "many-repetitions",
        "unit_relation": "unit-relation",
        "group_overlap": "group-overlap",
        "count_fibres": "count-fibres",
    }
    for name, record in records.items():
        run(f"05-entropy/check_{name}.py", record=f"05-entropy/{record}.txt")
    builds = [("verify_two_weights", "two-weights",
               ["-ffp-contract=off", "-fno-fast-math", "-frounding-math"])]
    if exact:
        builds.append(("verify_two_weights_exact", "two-weights-exact", ["-lgmpxx", "-lgmp"]))
    with tempfile.TemporaryDirectory(prefix="multiplicities-") as tmp:
        for name, record, flags in builds:
            print(f"\n[05-entropy/{name}.cpp]", flush=True)
            binary = Path(tmp) / name
            subprocess.run([cxx, "-std=c++17", "-O3", str(folder / (name + ".cpp")),
                            *flags, "-o", str(binary)], check=True)
            result = subprocess.check_output([str(binary)], text=True)
            check_output(result, f"05-entropy/{record}.txt")
            print(result.strip(), flush=True)
    if exact:
        run("05-entropy/replay_two_weights.py", record="05-entropy/two-weights-replay.txt")


def check_finishing_finite(full=False):
    """Run the finite scalar and symmetry checks, with an optional order-ten run."""
    folder = ROOT / "06-finishing"
    cxx = os.environ.get("CXX", "c++")
    flags = ["-fopenmp"] if full and os.environ.get("OMP_NUM_THREADS") else []
    with tempfile.TemporaryDirectory(prefix="last-discovery-") as tmp:
        binary = Path(tmp) / "verify_finishing"
        limit = 10 if full else 8
        print(f"\n[06-finishing/verify_finishing.cpp through {limit}]", flush=True)
        subprocess.run([cxx, "-std=c++17", "-O3", *flags, str(folder / "verify_finishing.cpp"),
                        "-o", str(binary)], check=True)
        result = subprocess.check_output([str(binary), str(limit)], text=True)
        if full:
            check_output(result, "06-finishing/finite.txt")
        else:
            reference = (folder / "finite.txt").read_text().splitlines()
            if result.splitlines() != reference[:limit-1] + ["PASS"]:
                raise SystemExit("Finite graph check disagrees with finite.txt")
        print(result.strip(), flush=True)
        run("06-finishing/verify_finite.py", str(binary), "7",
            record="06-finishing/finite-rational.txt")
        if full:
            three = Path(tmp) / "verify_three"
            subprocess.run([cxx, "-std=c++17", "-O3", str(folder / "verify_three.cpp"),
                            "-o", str(three)], check=True)
            run("06-finishing/verify_three.py", str(three), "1000",
                record="06-finishing/three.txt")


def check_python(topics):
    if 1 in topics:
        run("01-penney/verify_rotation.py")
        run("01-penney/audit_rotation.py")
    if 2 in topics:
        run("02-set-unions/check487716.py")
    if 3 in topics:
        runs = run("03-chess/verify.py")
        if len(runs.splitlines()) != 7 or not all(row.endswith(" OK") for row in runs.splitlines()):
            raise SystemExit("Expected 7 validated boards.")
        if sum(int(row.split()[-2]) for row in runs.splitlines()) != 2396:
            raise SystemExit("Directed-edge total inconsistent.")
    if 4 in topics:
        run("04-cubes/verify.py")
    if 5 in topics:
        run("05-entropy/verify.py", record="05-entropy/verification.txt")
        run("05-entropy/check_sparse.py")
    if 6 in topics:
        run("06-finishing/verify.py")
        run("06-finishing/verify_cuts.py")
        run("06-finishing/verify_siblings.py", record="06-finishing/check_siblings.txt")
    if 7 in topics:
        run("07-subtraction/verify.py")
        run("07-subtraction/verify_counts.py", record="07-subtraction/counts.txt")
        run("07-subtraction/verify_rigidity.py")
        run("07-subtraction/verify_prefix.py")
    if 8 in topics:
        run("08-gradients/verify.py")
        run("08-gradients/verify_ladder.py", record="08-gradients/ladder.txt")
    if 9 in topics:
        run("09-chess-teams/verify.py")
    if 10 in topics:
        run("10-magic/verify.py")
    if 11 in topics:
        run("11-pendants/verify.py", record="11-pendants/verification.txt")
        run("11-pendants/verify_mixed.py", record="11-pendants/mixed.txt")
        run("11-pendants/verify_joins.py", record="11-pendants/joins.txt")
        run("11-pendants/verify_lc.py", record="11-pendants/lc.txt")
    if 12 in topics:
        run("12-leaf-deletion/verify.py", record="12-leaf-deletion/verification.txt")
        run("12-leaf-deletion/verify_window.py", record="12-leaf-deletion/window.txt")
        run("12-leaf-deletion/verify_hubs.py", record="12-leaf-deletion/checks_hubs.txt")
    if 13 in topics:
        run("13-corona/verify.py", record="13-corona/verification.txt")


def check_cpp(topics):
    if 4 in topics:
        check_cubes()
    if 7 in topics:
        check_subsets()
    if 10 in topics:
        check_magic()
    if 12 in topics:
        check_balanced()


def check_extended(topics, *, entropy_exact, finishing_ten):
    if 7 in topics:
        run("07-subtraction/verify.py", "60", record="07-subtraction/verification-60.txt")
        run("07-subtraction/verify_rigidity.py", "128", record="07-subtraction/rigidity-128.txt")
        run("07-subtraction/verify_prefix.py", "48", record="07-subtraction/prefix-48.txt")
    if 12 in topics:
        run("12-leaf-deletion/check_spider.py", record="12-leaf-deletion/check_spider.txt")
        run("12-leaf-deletion/check_core.py", record="12-leaf-deletion/check_core.txt")
        run("12-leaf-deletion/check_degree.py", record="12-leaf-deletion/check_degree.txt")
        run("12-leaf-deletion/check_trees.py", record="12-leaf-deletion/check_trees.txt")
        run("12-leaf-deletion/check_powers.py", record="12-leaf-deletion/check_powers.txt")
        check_powers_direct()
    if 5 in topics:
        run("05-entropy/verify_fib_integer.py", record="05-entropy/fib_integer.txt")
        run("05-entropy/verify_multinacci_integer.py", record="05-entropy/multinacci_integer.txt")
        run("05-entropy/fib_check_tables.py")
        run("05-entropy/fib_derivative_check.py")
        run("05-entropy/check_chains.py", record="05-entropy/chain-checks.txt")
        run("05-entropy/verify_chain_initial_integer.py", record="05-entropy/chain-initial-integer.txt")
        check_chains()
        check_multiplicities(entropy_exact)
        for name in ("check_all_lines", "check_examples", "check_grouped_rank"):
            run(f"05-entropy/{name}.py", record=f"05-entropy/{name}.txt")
        run("05-entropy/verify_blocks.py", record="05-entropy/blocks.txt")
        run("05-entropy/verify_distinct.py", record="05-entropy/distinct.txt")
        run("05-entropy/verify_relations.py", record="05-entropy/relations.txt")
    if 11 in topics:
        for check in ("verify_ordinary", "audit_ordinary", "verify_scale", "verify_laurent", "verify_minors"):
            record = check.removeprefix("verify_")
            run(f"11-pendants/{check}.py", record=f"11-pendants/{record}.txt")
    if 6 in topics:
        check_finishing_finite(full=finishing_ten)
        run("06-finishing/verify_collision.py", record="06-finishing/collision.txt")
        run("06-finishing/verify_fine.py", record="06-finishing/fine-collision.txt")
        for name in ("check_powers", "check_one_state", "check_threshold",
                     "expand_threshold", "check_models", "check_rounding"):
            run(f"06-finishing/{name}.py", record=f"06-finishing/{name}.txt")
        run("06-finishing/verify_recovery.py", record="06-finishing/recovery.txt")
        run("06-finishing/verify_dense_recovery.py", record="06-finishing/dense-recovery.txt")
        run("06-finishing/check_nonregular.py", record="06-finishing/check_nonregular.txt")
        for name in ("check_power", "check_regular", "check_static", "check_missing"):
            run(f"06-finishing/{name}.py", record=f"06-finishing/{name}.txt")
        run("06-finishing/verify_window_recovery.py", record="06-finishing/window-recovery.txt")
        run("06-finishing/verify_random_rule.py", record="06-finishing/random-rule.txt")
        for name in ("conditional", "forest", "sublog", "pruned"):
            run(f"06-finishing/verify_{name}_recovery.py",
                record=f"06-finishing/{name}-recovery.txt")
        run("06-finishing/verify_terminal_recovery.py", "--max-order", "6",
            record="06-finishing/terminal-recovery.txt")
        run("06-finishing/verify_constant.py", record="06-finishing/constant-loglog.txt")
        run("06-finishing/verify_lengths.py", record="06-finishing/lengths.txt")
        run("06-finishing/verify_decorated.py", record="06-finishing/decorated.txt")
        run("06-finishing/verify_late.py", record="06-finishing/late-clocks.txt")
        run("06-finishing/verify_mixtures.py", record="06-finishing/mixtures.txt")
        run("06-finishing/verify_diverging.py", record="06-finishing/all-diverging.txt")
        run("06-finishing/verify_fixed.py", record="06-finishing/fixed-recovery.txt")
        run("06-finishing/verify_exact.py", record="06-finishing/exact.txt")
        run("06-finishing/check_many.py", record="06-finishing/check_many.txt")
        for name in ("check_shannon_core", "check_shannon_upper", "check_shannon_rare",
                     "check_tilt", "check_critical", "check_set_window"):
            run(f"06-finishing/{name}.py", record=f"06-finishing/{name}.txt")
        run("06-finishing/check_polygons.py", record="06-finishing/polygons.txt")
        run("06-finishing/verify_bounded_recovery.py", record="06-finishing/bounded-recovery.txt")
        run("06-finishing/verify_sparse_recovery.py", record="06-finishing/sparse-recovery.txt")
        for name in ("precise", "closure", "estimator"):
            run(f"06-finishing/verify_{name}.py", record=f"06-finishing/{name}.txt")
        run("06-finishing/verify_covariance.py", record="06-finishing/covariance.txt")
        run("06-finishing/verify_nonstar.py", record="06-finishing/nonstar.txt")
        for name in ("covariance_poly", "covariance_small", "nonstar_tight", "excursions"):
            run(f"06-finishing/verify_{name}.py", record=f"06-finishing/{name}.txt")
        run("06-finishing/verify_clocks.py", record="06-finishing/clocks.txt")
        run("06-finishing/verify_cuts.py", "--max-n", "6",
            record="06-finishing/verification_long.txt")


def main():
    if sys.version_info < (3, 10):
        raise SystemExit("Use Python 3.10 or later.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cpp", action="store_true",
                        help="Run the C++17 slab, subtraction, magic-square and balanced-spider checks.")
    parser.add_argument("--extended", action="store_true",
                        help="Also run the C++17 enumerations and larger graph, entropy, leaf deletion and game checks.")
    parser.add_argument("--entropy-exact", action="store_true",
                        help="Check the multiplicity paper including GMP and exact replay. "
                             "Combine with --extended for the other topics.")
    parser.add_argument("--finishing-ten", action="store_true",
                        help="Run the full graph score and symmetry checks through order ten "
                             "and the three-noncut calculation through order 1000.")
    parser.add_argument("--topic", type=int, choices=range(1, 14), nargs="+", metavar="N",
                        help="Limit the standard or extended suite to topic numbers 1 through 13.")
    args = parser.parse_args()
    topics = set(args.topic or range(1, 14))
    if args.cpp:
        if args.extended or args.entropy_exact or args.finishing_ten:
            parser.error("--cpp is a separate enumeration suite.")
        if args.topic and not topics <= {4, 7, 10, 12}:
            parser.error("--cpp supports only topics 4, 7, 10 and 12.")
        check_cpp(topics)
        return
    if not args.extended and (args.entropy_exact or args.finishing_ten):
        if args.topic:
            parser.error("Use --extended to combine --topic with a specialist check.")
        if args.entropy_exact:
            check_multiplicities(exact=True)
        if args.finishing_ten:
            check_finishing_finite(full=True)
        return
    if args.entropy_exact and 5 not in topics:
        parser.error("--entropy-exact requires topic 5.")
    if args.finishing_ten and 6 not in topics:
        parser.error("--finishing-ten requires topic 6.")

    check_python(topics)
    scope = ("topics " + ", ".join(f"{n:02d}" for n in sorted(topics))
             if args.topic else "all thirteen topics")
    print(f"\nPASS. Python checks completed for {scope}.", flush=True)
    if args.extended:
        check_cpp(topics)
        check_extended(topics, entropy_exact=args.entropy_exact, finishing_ten=args.finishing_ten)
        print("\nPASS. Extended checks completed.")


if __name__ == "__main__":
    main()
