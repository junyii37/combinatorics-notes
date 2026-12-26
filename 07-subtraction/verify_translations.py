"""Optional, unbounded linear-arithmetic check of Section 6.3-6.4.

Requires z3-solver. This checks the residue choices and common translations
assuming the local zero rule. There is no finite cutoff and no nonlinear
multiplication. It is not a formalization of the rest of the paper.
"""

from z3 import And, If, Ints, Not, Or, SolverFor, sat, unsat

a, e, M, J, u, Y, l, s = Ints("a e M J u Y l s")
b, H, f = M+e, M+e+a, e-a
r, v, y = J+u, u-a, Y+l
# On a genuine instance M, J and Y are 2ma, 2ja and 2ia. Relax this
# divisibility to necessary spacing inequalities. Every genuine instance
# still satisfies them. Additional, spurious instances are harmless.
def spacing(p, q):
    return Or(p == q, p <= q-2*a, p >= q+2*a)


common = [
    a > 0, e >= 1, e <= 2*a, a < b, M >= 0, J >= 0,
    0 <= u, u < 2*a, 1 <= r, r <= H,
    r != a, r != b, Or(M > 0, r < a, r > b), Or(e != a, u != a),
    spacing(M, 0), spacing(J, 0), spacing(M, J), spacing(M, J+2*a)
]
destination = [0 <= Y, Y <= M, spacing(Y, 0), spacing(Y, M),
               0 <= l, l < a, y < b]
# Every anchor is a genuine multiple of 2a on actual instances. The
# following sufficient tests can miss a block, but cannot invent one.
anchors = [z + k*a for z in (0, M, J, Y, M-J, M-Y, Y-J)
           for k in (-4, -2, 0, 2, 4)]


def inside(x, zero=True):
    """Certify the indicated value of D(x) on the fundamental interval."""
    start = x if zero else x-a
    found = Or([And(h <= start, start < h+a) for h in anchors])
    value = And(x < b, found) if zero else Or(x >= b, found)
    return And(0 <= x, x < H, value)


def base(x, zero=True):
    """At most one wrap is needed. The range test is itself checked."""
    z = If(x < 0, x+H, If(x >= H, x-H, x))
    return inside(z, zero)


def after(z):
    """Sufficient test for C(z)=1 by equation (8)."""
    return Or(And(0 <= z, z < b, inside(z, False), base(r+z+a, False)),
              And(b <= z, z < H, Or(base(r+z), inside(z-a))))


def before_or_after(z):
    # At c+z with -H <= z < 0, the earlier letter belongs to the pair word.
    return Or(And(-H <= z, z < 0, base(r+z)), after(z))


def gap(z):
    return If(e < a, And(M-a+e <= z, z < M), And(M+a <= z, z < b))


def maximum(x, z):
    return If(x >= z, x, z)


def minimum(x, z):
    return If(x <= z, x, z)


def require(name, assumptions, claim):
    solver = SolverFor("QF_LIA")
    solver.add(*common, *assumptions)
    if solver.check() != sat:
        raise AssertionError((name, "empty test domain"))
    solver.add(Not(claim))
    status = solver.check()
    if status != unsat:
        raise AssertionError((name, status, solver.model() if status == sat else ""))


def check(name, cond, t, w):
    # t is a true zero, c+t-H is a true zero, and any earlier C(s)=1
    # implies D(r+s)=1. A separate test verifies the shift of both heaps.
    require(name+" target", [cond], And(0 <= t, t < b, inside(t), base(r+t)))
    require(name+" gap", [cond],
            Or(s < 0, s >= t, Not(Or(gap(r+s), gap(r+s-H))), inside(s)))
    # The smallest allowed c is at least H+r. The initial translated
    # destination is therefore genuinely below c, even if it is >= H.
    claim = And(0 <= y+w, y+w < H+r, base(y+w), before_or_after(t+w))
    require(name+" shifts", [cond, *destination],
            Or(y == t, claim))
    print(f"  {name} passed", flush=True)


def run():
    # The rows are in paper order. All conditions and shifts are linear
    # expressions with if-then-else, also in cases involving j or m.
    check("small left", And(M == 0, r < a), 0, -1)
    check("small right", And(M == 0, r > b), a-1, 1)
    remaining = M > 0

    def row(name, cond, t, w):
        nonlocal remaining
        check(name, And(remaining, cond), t, w)
        remaining = And(remaining, Not(cond))

    row("1", r == H, If(e < a, 0, a-1),
        If(Y > 0, If(e == a, -2*a, H-2*a),
           If(e < a, maximum(M-y, M-a+e), M+1)))
    eta = r-M
    row("2", And(r > b, r != M+a), a-1,
        If(And(e < a, y == b-1), -a-maximum(e, r-b),
           If(l == a-1, -2*a-If(eta < a, eta, maximum(0, eta-2*a)), 1)))
    row("3", And(r < b, u < a, J == 0, e > a), M,
        If(l == 0, 2*a+maximum(0, f-u), -1))
    row("4", And(r < b, 0 < u, u < a), 0,
        If(l == 0, If(J > 0, -2*a, -minimum(a+e+u, 2*a)), -1))
    row("5", And(r < b, u == 0), If(e < a, 0, a-1),
        If(Y > 0, -2*a,
           If(e < a, If(J < M, M-r-1, maximum(2*a-y, a+e)),
              If(e > a, M-r+1, M+1))))
    row("6", And(e < a, v == 0), M-a-1, If(Or(l == a-1, y == b-1), a+e+1, 1))
    row("7", And(e < a, J == M-2*a, v == e), M-a-1,
        If(Or(y < M-2*a, y >= M), 2*a, maximum(a+e+1, M-y)))
    row("8", And(e < a, J == M-2*a, v > e), M, If(l == 0, e, -1))
    row("9", And(e > a, Or(v == 0, J == M)), M,
        If(y < M, 2*a, If(v == 0, H-1-M, -1)))
    check("10", remaining, a-1, If(Y > 0, -2*a, 1))
    print("PASS. 36 unsatisfiable negations over nonempty domains, no parameter bound.")


if __name__ == "__main__":
    run()
