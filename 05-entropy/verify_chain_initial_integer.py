"""Tighter starting-table bounds for the entropy increments, integer version."""
from fractions import Fraction

from verify_fib_integer import child, prove

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    for s, j in [(4, 2), (5, 2), (5, 3)]:
        print(f"s={s}  j={j}")
        tables = [({}, {j: 1}, {s - j: 1}, {}, s)]
        for k in (1, 2):
            tables = [child(t, left) for t in tables for left in (True, False)]
            prove(tables, k, s + 2*k, Fraction(1, 200), (0, 150, 100))
