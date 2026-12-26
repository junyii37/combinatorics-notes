"""Render the two ASCII placements in note.md. Run this file to update teams.svg."""

from pathlib import Path
import re


def render(bishops, knights):
    out = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="840" height="498" '
        'viewBox="0 0 840 498" role="img" aria-labelledby="title desc">',
        '<title id="title">Nonattacking chess teams</title>',
        '<desc id="desc">Four teams of 24 bishops on a 12 by 12 board and five teams '
        'of three knights on a 5 by 5 board. Letters identify teams. '
        'Both placements are transcribed below in the note.</desc>',
        '<rect width="840" height="498" rx="12" fill="#f8f9f8"/>',
        '<g font-family="Arial,sans-serif" text-anchor="middle" fill="#172f3f">',
        '<path stroke="#ced6da" d="M448 28V470"/>',
    ]
    for rows, x, y, size, title, detail in [
        (bishops, 32, 82, 32, "Bishops", "12 × 12   ·   4 teams of 24"),
        (knights, 494, 124, 60, "Knights", "5 × 5   ·   5 teams of 3"),
    ]:
        side = len(rows) * size
        mid = x + side // 2
        out += [
            f'<text x="{mid}" y="36" font-size="23" font-weight="bold">{title}</text>',
            f'<text x="{mid}" y="60" fill="#405966" font-size="16">{detail}</text>',
            f'<rect x="{x}" y="{y}" width="{side}" height="{side}" fill="#e9eff1"/>',
        ]
        dark = ''.join(f'M{x+j*size} {y+i*size}h{size}v{size}h-{size}Z'
                       for i in range(len(rows)) for j in range(len(rows)) if (i+j) % 2)
        out += [
            f'<path fill="#cddadf" d="{dark}"/>',
            f'<rect x="{x}" y="{y}" width="{side}" height="{side}" fill="none" stroke="#a3b4be"/>',
            f'<g font-size="{size//2}" font-weight="bold" fill="white">',
        ]
        palette = dict(zip("ABCDE", ("#006d65", "#ad4924", "#334f94", "#793c78", "#8b6104")))
        for i, row in enumerate(rows):
            for j, team in enumerate(row):
                if team == ".":
                    continue
                cx = x + j*size + size//2
                cy = y + i*size + size//2
                out.append(f'<circle cx="{cx}" cy="{cy}" r="{size*0.41:.1f}" fill="{palette[team]}"/>'
                           f'<text x="{cx}" y="{cy+round(size*0.18)}">{team}</text>')
        out.append('</g>')
    return '\n'.join(out + ['</g></svg>', ''])


if __name__ == '__main__':
    folder = Path(__file__).parent
    note = (folder / "note.md").read_text(encoding="utf-8")
    large, small, *_ = re.findall(r"~~~text\n(.*?)\n~~~", note, re.S)
    svg = render(large.splitlines(), small.splitlines())
    (folder / "teams.svg").write_text(svg, encoding="utf-8")
