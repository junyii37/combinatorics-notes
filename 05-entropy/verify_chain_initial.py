"""Two small refinements for the entropy increments. Requires python-flint 0.9.0."""

import verify_fibonacci_initial as initial

if __name__ == "__main__":
    initial.LIMITS = (0, 150, 100)
    for n0, j in [(4, 2), (5, 2), (5, 3)]:
        print(f"n0={n0}  j={j}", flush=True)
        level = [initial.seed(n0, j)]
        for k in (1, 2):
            level = [m for parent in level for m in initial.children(parent)]
            initial.check(level, n0 + 2 * k, k)
