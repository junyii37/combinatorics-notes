"""Independent checker for Math Magic 0207. Requires only Python 3.9+.

Each solution filename starts with a case label and an underscore. Dots
are empty cells, a and b are colored queens in Qxx, or rooks in zRRN.
Any other letter is the indicated chess piece. The checker evaluates
the attack graph directly on occupied positions, including blockers.
"""
from collections import Counter
import json
from pathlib import Path
import sys

def check(path, verbose=False):
    if not isinstance(path, Path): path = Path(path)
    label=path.name.split('_')[0]
    if len(label)==3 and label[0]=='Q' and label[1:].isdigit():
        pieces={'a':'Q','b':'Q'}
        rules={'a':Counter(b=int(label[1])),'b':Counter(a=int(label[2]))}
    elif label[0]=='x':
        pieces={c:c for c in label[1:]}
        rules={c:Counter({t:2 for t in pieces}) for c in pieces}
    elif label=='zRRN':
        pieces={'a':'R','b':'R','N':'N'}
        rules={c:Counter('abN') for c in pieces}
    else:
        pieces={c:c for c in label}
        rules={c:Counter([label[(i+1)%len(label)]]*2) for i,c in enumerate(label)}
    rows=path.read_text().strip().splitlines()
    if not rows or len(set(map(len,rows)))!=1:raise ValueError('Not rectangular')
    grid={(i+1,j+1):c for i,row in enumerate(rows) for j,c in enumerate(row) if c!='.'}
    count=Counter(grid.values())
    if set(pieces)!=set(count):raise ValueError('Wrong piece types')
    def targets(ij, kind):
        i,j=ij
        for p in grid:
            h,w=p[0]-i,p[1]-j
            if not h and not w: continue
            if kind=='N':
                if sorted((abs(h),abs(w)))==[1,2]:yield p
            elif kind=='K':
                if max(abs(h),abs(w))==1:yield p
            elif (kind in 'RQ' and h*w==0) or (kind in 'BQ' and abs(h)==abs(w)):
                d=max(abs(h),abs(w))
                if all((i+h//d*t,j+w//d*t) not in grid for t in range(1,d)):yield p
    total=0
    for p,c in grid.items():
        hits=list(targets(p,pieces[c]))
        attack=Counter(grid[t] for t in hits)
        if verbose: print(c,p,'->',[(grid[t],*t) for t in hits])
        if attack!=rules[c]:
            raise ValueError(f'{path} {p}: {c} attacks {dict(attack)}, expected {dict(rules[c])}')
        total+=len(hits)
    print(path.name, len(rows), 'x', len(rows[0]), dict(count),'directed attacks',total,'OK')
    return total

if __name__=='__main__':
    args=[a for a in sys.argv[1:] if a!='-v']
    files=list(map(Path,args)) or sorted((Path(__file__).parent/'found').glob('*.txt'))
    expected={'Q35','Q36','Q45','xBN','xKN','xRN','zRRN'}
    if not args and (len(files)!=len(expected) or {f.name.split('_')[0] for f in files}!=expected):
        sys.exit('Expected one board for each of the seven solved cases')
    if not args:
        # The labels and initial selection in the atlas depend on board order.
        html = Path(__file__).with_name('atlas.html').read_text(encoding='utf-8')
        data, _ = json.JSONDecoder().raw_decode(html.split('const data=', 1)[1])
        boards = [(f.name.split('_')[0], f.read_text().strip().splitlines()) for f in files]
        if list(data['boards'].items()) != boards:
            sys.exit('Atlas boards or their order differ from the seven certificates')
    for file in files:check(file,'-v' in sys.argv)

