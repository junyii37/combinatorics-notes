"""Audit exact arithmetic and coverage in the adjacent verify_ordinary.py.

Run with Python 3.10+ and assertions enabled. The verifier is instrumented
in memory. After it runs, an independent sweep checks each closed domain
against all its terminal boxes, including the shared subdivision edges.
"""

import ast
from collections import Counter, defaultdict
from fractions import Fraction as F
from pathlib import Path


class ArithmeticAudit(ast.NodeTransformer):
    """Check the types and results at every division and exponentiation."""

    def __init__(self):
        self.sites = []
        self.hits = Counter()

    def visit_Constant(self, node):
        assert type(node.value) not in (float, complex), node.lineno
        return node

    def visit_BinOp(self, node):
        self.generic_visit(node)
        if not isinstance(node.op, (ast.Div, ast.FloorDiv, ast.Pow)):
            return node
        site = len(self.sites)
        self.sites.append((node.lineno, node.col_offset, type(node.op)))
        call = ast.Call(func=ast.Name(id='_audit_operation', ctx=ast.Load()),
                        args=[ast.Constant(site), node.left, node.right],
                        keywords=[])
        return ast.copy_location(call, node)

    def evaluate(self, site, a, b):
        line, column, op = self.sites[site]
        assert type(a) in (int, F) and type(b) in (int, F), (line, column, a, b)
        if op is ast.Pow:
            assert type(b) is int and (b >= 0 or type(a) is F), (line, column)
            result = a**b
        else:
            assert b > 0, (line, column, b)
            if op is ast.Div:
                assert type(a) is F or type(b) is F, (line, column)
                result = a/b
            else:
                result = a//b
        assert type(result) in (int, F), (line, column, result)
        self.hits[site] += 1
        return result

    def check(self):
        missing = [where for i, where in enumerate(self.sites) if not self.hits[i]]
        assert self.sites and not missing, missing
        print(f'Exact arithmetic verified at all {len(self.sites)} sites '
              f'over {sum(self.hits.values())} operations.')


def sweep(cells, right, upper):
    """Check an exact closed tiling of [1,right] by [0,upper]."""
    assert cells and right > 1
    assert all(1 <= a < b <= right and 0 <= c < d <= upper for a, b, c, d in cells)
    assert sum((b-a)*(d-c) for a, b, c, d in cells) == (right-1)*upper
    edges = sorted({x for a, b, _, _ in cells for x in (a, b)})
    assert edges[0] == 1 and edges[-1] == right
    for left, end in zip(edges, edges[1:]):
        spans = sorted((c, d) for a, b, c, d in cells if a <= left and end <= b)
        assert spans and spans[0][0] == 0 and spans[-1][1] == upper
        assert all(top == bottom for (_, top), (bottom, _) in zip(spans, spans[1:]))


def main():
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    source = Path(__file__).with_name('verify_ordinary.py')
    tree = ast.parse(source.read_text(encoding='utf-8'), filename=str(source))
    arithmetic = ArithmeticAudit()
    checked = ast.fix_missing_locations(arithmetic.visit(tree))
    namespace = {'__name__': '_checked_verifier', '__file__': str(source),
                 '_audit_operation': arithmetic.evaluate}
    exec(compile(checked, str(source), 'exec'), namespace)

    calls = Counter()
    terminal = defaultdict(list)
    small = namespace['small_box']
    large = namespace['large_box']

    def record(key, original, box):
        assert all(type(x) is F for x in box), box
        calls[key] += 1
        result = original(*key, *box)
        if result is not None:
            if len(key) == 3:
                assert result in ('empty', 'mean', 'second')
            else:
                assert result in ('empty', 'analytic')
            terminal[key].append(box)
        return result

    def record_small(b, nlo, nhi, cl, ch, ll, lh):
        return record((b, nlo, nhi), small, (cl, ch, ll, lh))

    def record_large(b, cl, ch, bl, bh):
        return record((b,), large, (cl, ch, bl, bh))

    namespace['small_box'] = record_small
    namespace['large_box'] = record_large
    namespace['main']()
    arithmetic.check()

    bands = namespace['BANDS']
    assert bands[0][0] == 2 and bands[-1][1] is None
    for i, (nlo, nhi) in enumerate(bands):
        assert type(nlo) is int and nlo >= 2
        if i+1 < len(bands):
            assert type(nhi) is int and nlo <= nhi and nhi+1 == bands[i+1][0]
    assert namespace['B0'] == 8 and namespace['LIMIT'] == 12
    assert namespace['GAP'] == F(9, 8) and namespace['E'] == F(68, 25)
    blocks = [*range(3, 8), None]
    required = {(b, nlo, nhi) for b in blocks for nlo, nhi in bands}
    required.update((b,) for b in blocks)
    assert set(terminal) == set(calls) == required
    for key, cells in terminal.items():
        sweep(cells, key[0] or 12, 12 if len(key) == 3 else 1)
        assert calls[key] == 2*len(cells)-1
    print(f'PASS. Closed coverage of {len(required)} domains verified with '
          f'{sum(map(len, terminal.values()))} terminal boxes '
          f'from {sum(calls.values())} calls.')


if __name__ == '__main__':
    main()
