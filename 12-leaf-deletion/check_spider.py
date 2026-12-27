"""Independent finite checks for the spider asymptotic proof. Python 3.10+."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from math import comb
from math import factorial as fact


def partitions(n, lo=1):
    if n == 0:
        yield ()
        return
    for i in range(lo, n + 1):
        for tail in partitions(n - i, i):
            yield (i,) + tail


@cache
def delete(initial, others):
    """Unnormalised final residues of one specified winning arm by actual discrete deletion."""
    if not initial:
        return ()
    if not others:
        return (F(0),) * (initial - 1) + (F(1),)
    nxt = [F(0)] * initial
    prev = delete(initial - 1, others)
    for d, p in enumerate(prev):
        nxt[d] += p
    for idx in range(len(others)):
        rest = list(others)
        rest[idx] -= 1
        for d, p in enumerate(delete(initial, tuple(sorted(x for x in rest if x)))):
            nxt[d] += p
    return tuple(p / (1 + len(others)) for p in nxt)


@cache
def product(others):
    """Exponential polynomial G(s), indexed by (a,u) for s^u exp(-as)."""
    if not others:
        return {(0, 0): F(1)}
    rest = product(others[1:])
    out = rest.copy()
    for (a, u), p in rest.items():
        for j in range(others[0]):
            k = (a + 1, u + j)
            out[k] = out.get(k, F(0)) - p / fact(j)
    return out


@cache
def clock(w, others):
    """Integrate each term of P_(w-d)(s) G'(s)."""
    g = product(others)
    dist = []
    for j in range(w - 1, -1, -1):
        val = F(0)
        for (a, u), p in g.items():
            if u:
                val += p * u * fact(u + j - 1) / (fact(j) * (a + 1) ** (u + j))
            if a:
                val -= p * a * fact(u + j) / (fact(j) * (a + 1) ** (u + j + 1))
        dist.append(val)
    return tuple(dist)


@cache
def depth(dist):
    return tuple(
        sum(p * comb(d, j) / 2**d for d, p in enumerate(dist, 1)) for j in range(len(dist) + 1)
    )


@cache
def residual(s, l):
    a = [s**h / F(fact(h)) for h in range(l - 1, -1, -1)]
    tot = sum(a)
    return tuple(x / tot for x in a)


@cache
def envelope(beta, n):
    return (beta / (1 + beta),) + tuple(
        2 * beta / (1 + beta) ** 2 * ((1 - beta) / (1 + beta)) ** (j - 1)
        for j in range(1, n + 1)
    )


def close_mass(rows, k):
    total = sum((Counter(dict(enumerate(row))) for row in rows), Counter())
    ans = sum(p * q for i, p in total.items() for j, q in total.items() if i + j < k)
    for row in rows:
        ans += sum(
            p * q
            for i, p in enumerate(row)
            for j, q in enumerate(row)
            if i + j >= k and abs(i - j) < k
        )
    return ans


def audit(lengths):
    n = max(lengths)
    t = F(n + 1)
    beta = 1 / t
    z = envelope(beta, 2 * n)
    group = Counter(lengths)
    stats = []
    for l, m in group.items():
        others = list(lengths)
        others.remove(l)
        others = tuple(others)
        dist = delete(l, others)
        assert dist == clock(l, others)
        w = sum(dist)
        assert w > 0
        # Take an arbitrary synthetic mixture of two conditional laws given I=i,S=s with s>=t.
        a = depth(residual(t, l))
        b = depth(residual(t + F(n, 2), l))
        p = tuple((x + 2 * y) / 3 for x, y in zip(a, b))
        assert sum(p) == 1 and p[1] <= 3 * p[0] and all(x >= y for x, y in zip(p[1:], p[2:]))
        assert all(sum(p[: j + 1]) >= sum(z[: j + 1]) for j in range(l + 1))
        stats.extend([tuple(w * x for x in p)] * m)
    assert sum(map(sum, stats)) == 1
    z2 = beta / (1 + beta) ** 2
    for k in range(1, n + 2):
        true = close_mass(stats, k)
        low = sum(sum(row[: 2 * k]) for row in stats)
        inside = sum(sum(row[: (k + 1) // 2]) for row in stats)
        assert low <= 12 * inside and inside**2 <= true
        cross = sum(
            x * y for j, x in enumerate(z[:k]) for h, y in enumerate(z[:k]) if j + h < k
        )
        sq = sum(x * x for row in stats for x in row[2 * k :])
        assert true >= cross + (2 * k - 1) * sq
        dot = sum(x * y for row in stats for x, y in zip(row[2 * k :], z[2 * k :]))
        assert dot >= z2 + z[0] * z[1] - z[1] * low
        assert dot**2 <= len(stats) * z2 * sq
    return len(group), n + 1


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    g = labels = checks = 0
    for n in range(3, 17):
        for lengths in partitions(n):
            if len(lengths) < 3:
                continue
            a, b = audit(lengths)
            g += 1
            labels += a
            checks += b
        print(n, g, labels, checks, flush=True)
