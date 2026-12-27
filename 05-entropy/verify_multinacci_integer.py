"""Second, integer-only curvature certificate for orders 3 to 9."""

from fractions import Fraction

from verify_fib_integer import prove

TARGETS = (560, 120, 40, 20, 10, 5)


def next_level(tables, d):
    def shift(poly, amount):
        return {key + amount: value for key, value in poly.items()}

    def add(a, b):
        return {key: a.get(key, 0) + b.get(key, 0) for key in a.keys() | b.keys()}

    for a, b, c, f, e in tables:
        x, y = add(a, c), add(b, f)
        yield shift(x, d - 1), shift(y, d - 1), c, f, e + d - 1
        yield shift(a, d), shift(b, d), shift(x, 1), shift(y, 1), e + d + 1


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    for d in range(3, 10):
        print(f"d={d}", flush=True)
        tables = [({}, {d: 1}, {1: 1}, {}, d + 1)]
        for k in range(6):
            prove(tables, k, d * (k + 1) + 1, Fraction(1, 12), TARGETS)
            tables = list(next_level(tables, d))


if __name__ == "__main__":
    main()
