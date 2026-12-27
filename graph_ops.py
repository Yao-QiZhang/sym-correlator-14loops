"""Small exact graph routines shared by the two high-loop readers.

Supports are tuples of neighbour bit sets. Numerator edges are sorted pairs
with repetitions. Positive and negative powers have already been cancelled.
"""
from collections import Counter
from itertools import combinations

PAIRS = [(i,j) for j in range(18) for i in range(j)]


def bits(mask):
    while mask:
        b = mask & -mask
        yield b.bit_length()-1
        mask ^= b


def pair(i,j):
    return (i,j) if i < j else (j,i)


def pairs(word):
    if word == '-':
        return ()
    if len(word)%2:
        raise ValueError(word)
    return tuple(sorted(pair(ord(i)-97,ord(j)-97) for i,j in zip(word[::2],word[1::2])))


def word(edges):
    return ''.join(chr(97+i)+chr(97+j) for i,j in edges) or '-'


def support(n, edges):
    g = [0]*n
    for i,j in edges:
        if not 0 <= i < j < n or g[i] >> j & 1:
            raise ValueError((i,j))
        g[i] |= 1 << j
        g[j] |= 1 << i
    return tuple(g)


def positive(g):
    return tuple((i,j) for i,r in enumerate(g) for j in bits(r) if i < j)


def check(g,e):
    need = [r.bit_count()-4 for r in g]
    for i,j in e:
        if not 0 <= i < j < len(g) or g[i] >> j & 1:
            raise ValueError('invalid numerator')
        need[i] -= 1
        need[j] -= 1
    if any(need) or support(len(g),positive(g)) != g:
        raise ValueError('degree or support')


def _partition(g,e=(),root=None):
    """Refine ordered cells by the multiset of signed incidences in each cell."""
    m = [[r>>j & 1 for j in range(len(g))] for r in g]
    for i,j in e:
        m[i][j] -= 1
        m[j][i] -= 1
    def refine(cells):
        while True:
            new = []
            for cell in cells:
                if len(cell)<2:
                    new.append(cell)
                    continue
                groups = {}
                for i in cell:
                    key = tuple(tuple(sorted(m[i][j] for j in c)) for c in cells)
                    groups.setdefault(key,[]).append(i)
                new.extend(tuple(groups[k]) for k in sorted(groups))
            if len(new)==len(cells):
                return new
            cells = new
    cells = [(root,)] if root is not None else []
    cells.append(tuple(i for i in range(len(g)) if i!=root))
    return m, refine, refine(cells)


def canonical(g,e,root=None):
    """Exact signed canonical form. Individualize ties, using no hash as an identity."""
    matrix, refine, cells = _partition(g,e,root)
    def rec(cells):
        for j,cell in enumerate(cells):
            if len(cell)>1:
                return min(rec(refine(cells[:j]+[(i,),tuple(a for a in cell if a!=i)]+cells[j+1:]))
                           for i in cell)
        p = [c[0] for c in cells]
        return bytes(16+matrix[u][v] for j,u in enumerate(p) for v in p[:j])
    return rec(cells)


def group(g):
    """All nonidentity support automorphisms, with exact adjacency checks."""
    _,_,cells = _partition(g)
    if len(cells)==len(g):
        return []
    options = {i:sum(1<<x for x in c) for c in cells for i in c}
    maps = []
    p = [-1]*len(g)
    def visit(free, choices, changed):
        if not choices:
            if changed:
                maps.append(tuple(p))
            return
        i = min(choices,key=lambda j:(choices[j]&free).bit_count())
        for k in bits(choices[i]&free):
            p[i] = k
            sub = {j:v & (g[k] if g[i]>>j & 1 else ~g[k]) for j,v in choices.items() if j!=i}
            visit(free^(1<<k),sub,changed or i!=k)
    visit((1<<len(g))-1,options,False)
    return maps


def moved(e,p):
    return tuple(sorted(pair(p[i],p[j]) for i,j in e))


def decorations(g):
    """The labelled lexicographic order of repeated nonedges in the native decks."""
    cap = [r.bit_count()-4 for r in g]
    path = []
    def rec(live,start):
        if not live:
            yield tuple(path)
            return
        bit = live & -live
        i = bit.bit_length()-1
        choices = (live^bit) & ~g[i] & ~((1<<start)-1)
        cap[i] -= 1
        if not cap[i]:
            live ^= bit
        for j in bits(choices):
            cap[j] -= 1
            path.append((i,j))
            yield from rec(live if cap[j] else live^(1<<j), j if cap[i] else 0)
            path.pop()
            cap[j] += 1
        cap[i] += 1
    yield from rec(sum(1<<i for i,x in enumerate(cap) if x), 0)


def connected(g,mask):
    seen = mask & -mask
    left = seen
    while left:
        b = left & -left
        i = b.bit_length()-1
        r = g[i] & mask & ~seen
        seen |= r
        left = (left^b)|r
    return seen==mask


def quads(g):
    """A pair of triangular faces or an induced facial square on an active support."""
    for a,c in combinations(range(len(g)),2):
        for b,d in combinations(bits(g[a]&g[c]),2):
            if g[b]>>d & 1:
                continue
            diag = pair(a,c)
            other = pair(b,d)
            rim = (1<<a)|(1<<b)|(1<<c)|(1<<d)
            if g[a]>>c & 1:
                yield rim, diag, (other,)
            elif diag < other and connected(g,((1<<len(g))-1)^rim):
                yield rim, None, (diag,other)


def hubs(g):
    for i,r in enumerate(g):
        if r.bit_count()==4 and all((g[j]&r).bit_count()==2 for j in bits(r)):
            yield i


def extensions(g,e):
    """Generate each square descendant once across distinct lower signed orbits.

    First quotient marked insertion sites by the lower signed stabilizer.
    In the result, keep the least rooted hub type. If several hubs have the
    same rooted canonical form, they are related by an exact automorphism.
    Deleting any one such hub yields the same marked lower orbit.
    """
    stabilizer = [p for p in group(g) if moved(e,p)==e]
    n = len(g)
    for rim,diag,extra in quads(g):
        if any(sum(1<<p[i] for i in bits(rim)) < rim for p in stabilizer):
            continue
        h = list(g)+[rim]
        if diag:
            i,j = diag
            h[i] ^= 1<<j
            h[j] ^= 1<<i
        for i in bits(rim):
            h[i] |= 1<<n
        h = tuple(h)
        edges = tuple(sorted(e+extra))
        key = lambda i: tuple(sorted(h[j].bit_count() for j in bits(h[i])))
        target = key(n)
        centres = [(i,key(i)) for i in hubs(h) if i!=n]
        if any(k<target for i,k in centres):
            continue
        tied = [i for i,k in centres if k==target]
        if tied:
            ref = canonical(h,edges,n)
            if any(canonical(h,edges,i)<ref for i in tied):
                continue
        yield h,edges


def isomorphisms(g,h):
    """Maps from g to h. Ordered refinement narrows the exact search."""
    if len(g)!=len(h):
        return
    _,_,a = _partition(g)
    _,_,b = _partition(h)
    if list(map(len,a))!=list(map(len,b)):
        return
    choices = {i:sum(1<<j for j in y) for x,y in zip(a,b) for i in x}
    p = [0]*len(g)
    def visit(left,opts):
        if not opts:
            yield tuple(p)
            return
        i = min(opts,key=lambda j:(opts[j]&left).bit_count())
        for j in bits(opts[i]&left):
            p[i] = j
            sub = {k:v & (h[j] if g[i]>>k & 1 else ~h[j]) for k,v in opts.items() if k!=i}
            yield from visit(left^(1<<j),sub)
    yield from visit((1<<len(g))-1,choices)


def square_parents(g):
    """Return None for a direct support or the possible nonzero SQ parents.

    The two inserted diagonals must hit at least one numerator. A hit removes
    one copy, so repeated negative edges need no separate case. Each parent
    comes with its lift map and the numerator factors to put back.
    """
    for u in hubs(g):
        rim = g[u]
        if not connected(g,((1<<len(g))-1)^rim^(1<<u)):
            continue
        diag = [(i,j) for i,j in combinations(bits(rim),2) if not g[i]>>j & 1]
        if len(diag)!=2:
            raise ValueError('invalid rim')
        lift = tuple(i for i in range(len(g)) if i!=u)
        shrink = lambda i:i-(i>u)
        base = [(shrink(i),shrink(j)) for i,j in positive(g) if u not in (i,j)]
        parents = []
        for keep in [None,*diag]:
            edges = base+([] if keep is None else [tuple(map(shrink,keep))])
            p = support(len(lift),edges)
            if all(v.bit_count()>=4 for v in p):
                parents.append((p,lift,tuple(e for e in diag if e!=keep)))
        return parents
    return None
