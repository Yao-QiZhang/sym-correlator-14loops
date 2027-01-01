"""Optional graph check for the 66 double-triangle equations. Requires NetworkX."""
from collections import Counter, defaultdict
from itertools import combinations

import networkx as nx


def require(condition, where):
    if not condition:
        raise ValueError(where)


def unpack(record, n):
    """Net powers of propagators. A numerator contributes a negative power."""
    a = [[0] * n for _ in range(n)]
    for field, sign in (("den", 1), ("num", -1)):
        for edge in record[field].split():
            i, j = map("abcdefghijklmnopqr".index, edge)
            require(0 <= i < j < n and sign * a[i][j] >= 0, edge)
            a[i][j] += sign
            a[j][i] += sign
    require(all(sum(r) == 4 for r in a), "wrong conformal weight")
    return a


def support(a):
    g = nx.Graph()
    g.add_nodes_from(range(len(a)))
    g.add_edges_from((i, j) for i, j in combinations(g, 2) if a[i][j] > 0)
    return g


def allowed(a):
    g = support(a)
    return max(map(max, a)) <= 1 and nx.is_connected(g) and nx.check_planarity(g)[0]


class Graphs:
    """Match the full signed graph up to relabelling, respecting cusp marks."""
    def __init__(self):
        self.groups = defaultdict(list)

    def find(self, a, mark=(), insert=None):
        g = nx.Graph()
        for i, row in enumerate(a):
            role = 1 if i in mark[:1] else 2 if i in mark[1:] else 0
            g.add_node(i, color=(role, tuple(sorted(row))))
        g.add_weighted_edges_from((i, j, a[i][j]) for i, j in combinations(g, 2) if a[i][j])
        key = tuple(sorted(nx.get_node_attributes(g, "color").values()))
        for name, h in self.groups[key]:
            if nx.is_isomorphic(g, h, node_match=dict.__eq__, edge_match=dict.__eq__):
                require(insert is None, f"duplicate graphs {insert} and {name}")
                return name
        if insert is None:
            raise ValueError("unlisted graph")
        self.groups[key].append((insert, g))


def preimages(t, mark):
    """Split z into the ordered pair x,y and test all allowed incident powers."""
    x, a, b = mark
    y = len(t)
    m = [r + [0] for r in t] + [[0] * (y + 1)]
    m[a][b] -= 1
    m[b][a] -= 1
    for i in mark:
        m[i][y] = m[y][i] = 1
    free = sorted(set(range(y)) - set(mark), key=lambda j: -t[x][j])
    for j in free:
        m[x][j] = m[j][x] = 0
    g = support(m)
    if max(map(max, m)) > 1 or not nx.check_planarity(g)[0]:
        return

    # The three fixed edges at each end leave net degree one to distribute.
    # Unassigned positive powers give a lower bound on the edges still needed.
    needed = [0] * (len(free) + 1)
    for i in reversed(range(len(free))):
        needed[i] = needed[i + 1] + max(t[x][free[i]], 0)

    def split(i, left):
        if i == len(free):
            if left == 0 and nx.is_connected(g):
                require(all(sum(r) == 4 for r in m), "bad lift")
                yield m
            return
        j = free[i]
        total = t[x][j]
        # u+v=total and u,v<=1. Include (1,-1) and (-1,1) for zero powers.
        for u in range(total - 1, 2):
            v = total - u
            edges = [(z, j) for z, w in ((x, u), (y, v)) if w == 1]
            if g.number_of_edges() + len(edges) + needed[i + 1] > 3 * len(m) - 6:
                continue
            m[x][j] = m[j][x] = u
            m[y][j] = m[j][y] = v
            g.add_edges_from(edges)
            if not edges or nx.check_planarity(g)[0]:
                yield from split(i + 1, left - u)
            g.remove_edges_from(edges)

    yield from split(0, 1)


def check(data):
    lower, upper, images = Graphs(), Graphs(), Graphs()
    for n, library in ((17, lower), (18, upper)):
        for record in data[f"graphs{n}"]:
            a = unpack(record, n)
            require(allowed(a), record["id"])
            library.find(a, insert=record["id"])
    anchors = Graphs()
    for p in data["parameters"]:
        a = unpack(p, 17)
        require(allowed(a), p["name"])
        anchors.find(a, insert=p["name"])

    for eq in data["equations"]:
        t = unpack(eq, 17)
        mark = tuple(map("abcdefghijklmnopq".index, eq["cusp"]))
        z, a, b = mark
        require(len(set(mark)) == 3 and t[z][a] == t[z][b] == 1, eq["row"])
        images.find(t, mark, insert=eq["row"])
        rhs = lower.find(t) if allowed(t) else None
        require(rhs == eq["rhs"], f"wrong right-hand side in {eq['row']}")
        counts = Counter(upper.find(m) for m in preimages(t, mark))
        # The cusp is fixed and labelled. Both orders of the split were counted.
        require(counts == {k: 2 * v for k, v in eq["lhs"].items()}, eq["row"])
    print("All 66 marked images and their planar preimages agree.")
