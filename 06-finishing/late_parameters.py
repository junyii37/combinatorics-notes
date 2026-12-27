"""Finite-step return parameters for the independent geometric clocks.

Use clock_rates(adj, steps, threshold) with zero-based simple adjacency sets.
The optional threshold is an exact rational drop tolerance for hitting
probabilities. The default 0 gives the exact finite-step rates. These are the
numerators s_i of the success probabilities s_i / sum(degrees).
"""
from fractions import Fraction
from math import lcm


def hit_tables(adj, target, steps, threshold, scale):
    """Yield sparse integer numerators and their common denominator."""
    den = 1
    table = {target: 1}
    yield table, den
    for _ in range(steps):
        raw = {}
        for z, value in table.items():
            for v in adj[z]:
                raw[v] = raw.get(v, 0) + value
        den *= scale
        a, b = threshold.numerator, threshold.denominator
        cutoff = (den*a + b - 1)//b
        table = {target: den}
        for v, value in raw.items():
            if v != target:
                value *= scale//len(adj[v])
                if value >= cutoff:
                    table[v] = value
        yield table, den


def clock_rates(adj, steps, threshold=0):
    """Compute all s_i or upper approximations as fractions, for steps >= 1."""
    threshold = Fraction(threshold)
    if not (isinstance(steps, int) and steps >= 1 and 0 <= threshold <= 1):
        raise ValueError("Use a positive integer duration and a threshold in [0,1]")
    if len(adj) < 2 or any(not row or i in row or len(set(row)) != len(row) or
                           any(j < 0 or j >= len(adj) or i not in adj[j] for j in row)
                           for i, row in enumerate(adj)):
        raise ValueError("Expected symmetric simple adjacency sets without isolates")
    scale = lcm(*map(len, adj))
    rates = []
    for i, row in enumerate(adj):
        for values, den in hit_tables(adj, i, steps-1, threshold, scale):
            pass
        rates.append(len(row) - Fraction(sum(values.get(v, 0) for v in row), den))
    return rates
