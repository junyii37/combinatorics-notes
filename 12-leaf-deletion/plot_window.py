"""Render the 32 certified intervals in window.txt, using their midpoints for display."""
from pathlib import Path
import re


def render(transcript):
    triples = [(int(n), int(lo), int(hi)) for n, lo, hi in
               re.findall(r'N=(\d+).+? in \[(-?\d+),(-?\d+)\]', transcript)]
    if [n for n, _, _ in triples] != list(range(277792, 277824)):
        raise ValueError('Incomplete or reordered transcript.')
    out = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="920" height="440" '
        'viewBox="0 0 920 440" role="img" aria-labelledby="title desc">',
        '<title id="title">Collision probability for 32 balanced spiders with 16 arms</title>',
        '<desc id="desc">The difference from the path is negative only at 277808 '
        'and 277823 edges. At all 30 other sizes the spider has higher probability.</desc>',
        '<rect width="920" height="440" rx="10" fill="#faf9f6"/>',
        '<g font-family="Arial,sans-serif" fill="#203844">',
        '<text x="35" y="40" font-size="24" font-weight="bold">Which tree has fewer collisions?</text>',
        '<text x="35" y="69" font-size="17">Spider minus path, in billionths of probability</text>',
        '<g font-size="15" font-weight="bold">',
        '<circle cx="586" cy="37" r="5" fill="#176e77"/><text x="599" y="42">Path lower</text>',
        '<circle cx="733" cy="37" r="5" fill="#ba491f"/><text x="746" y="42">Spider lower</text>',
        '</g>',
    ]
    for value in range(0, 31, 5):
        y = 310 - 7*value
        colour = "#375564" if value == 0 else "#dce1df"
        out.append(f'<path d="M62 {y}H887" stroke="{colour}"/>'
                   f'<text x="47" y="{y+5}" text-anchor="end" font-size="15">{value}</text>')
    for index, (n, lo, hi) in enumerate(triples):
        if not (0 < hi-lo <= 2 and lo*hi > 0):
            raise ValueError('Unexpected interval.')
        x = 87 + index*25
        y = 310 - 7*(lo+hi)/2_000_000
        colour = "#176e77" if lo > 0 else "#ba491f"
        out.append(f'<line x1="{x}" x2="{x}" y1="310" y2="{y:.2f}" stroke="{colour}" stroke-width="2"/>'
                   f'<circle cx="{x}" cy="{y:.2f}" r="4.6" fill="{colour}"/>')
        if index in (0, 8, 16, 24, 31):
            out.append(f'<text x="{x}" y="382" font-size="16" fill="{colour}" '
                       f'text-anchor="middle">{n:,}</text>')
        if hi < 0:
            out.append(f'<text x="{x}" y="{y+21:.2f}" text-anchor="middle" '
                       f'font-weight="bold" font-size="15" fill="{colour}">{(lo+hi)/2_000_000:.3f}</text>')
    out.append('<text x="473" y="417" font-size="17" text-anchor="middle">Number of edges</text>')
    return '\n'.join(out+['</g></svg>', ''])


if __name__ == '__main__':
    here = Path(__file__).parent
    svg = render((here / 'window.txt').read_text(encoding='utf-8'))
    (here / 'window.svg').write_text(svg, encoding='utf-8')
