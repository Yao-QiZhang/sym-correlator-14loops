"""Check the rational elimination for the four local systems in Appendix A.3."""
import csv
import json
from collections import Counter, defaultdict
from fractions import Fraction as Q
from pathlib import Path

BASE = Path(__file__).resolve().parent


def load(name):
    return json.loads((BASE / name).read_text(encoding="utf-8"))


def add_scaled(dest, row, scale):
    for col, entry in row.items():
        dest[col] = dest.get(col, 0) + scale * entry
        if not dest[col]:
            del dest[col]


def rank(rows, columns):
    """Eliminate on the indicated columns, keeping only nonzero entries."""
    pivots = {}
    for row in rows:
        v = {k: Q(row[k]) for k in columns if row.get(k)}
        while v:
            j = min(v)
            if j not in pivots:
                pivots[j] = {k: a / v[j] for k, a in v.items()}
                break
            add_scaled(v, pivots[j], -v[j])
    return len(pivots)


def ranks(rows, parameters):
    """Count rows and upper coefficients, then compute the three matrix ranks."""
    unknowns = set().union(*rows) - {"constant"}
    upper = unknowns - parameters
    return (len(rows), len(upper), rank(rows, upper),
            rank(rows, unknowns), rank(rows, unknowns | {"constant"}))


def project(rows, parameters):
    """Sum each group with the supplied weights and check upper cancellation."""
    sums = defaultdict(dict)
    for label, row, weight in rows:
        add_scaled(sums[label], row, Q(weight))
    for label, row in sorted(sums.items()):
        assert row and set(row) <= (parameters | {"constant"}), label
        print(" ", label, "coefficients of relation:", {k: str(v) for k, v in row.items()})
    return sums


def check_solution(relations, values):
    point = {k: Q(x) for k, x in values.items()}
    assert rank(relations, point) == len(point)
    point["constant"] = 1
    for row in relations:
        assert sum(a * point[k] for k, a in row.items()) == 0


def dt18():
    print("18 -> 17, double triangles")
    data = load("system.json")
    names = [p["name"] for p in data["parameters"]]
    lower = {g["id"]: dict(zip(["constant"] + names, map(Q, g["affine"])))
             for g in data["graphs17"]}
    lower[None] = {}
    rows = []
    for eq in data["equations"]:
        row = eq["lhs"].copy()
        add_scaled(row, lower[eq["rhs"]], -1)
        rows.append((eq["row"][0], row, eq["multiplier"]))

    assert Counter(k for k, _, _ in rows) == dict(A=15, B=12, C=7, D=22, E=10)
    assert ranks([r for _, r, _ in rows], set(names)) == (66, 69, 61, 66, 66)
    result = project(rows, set(names))
    values = dict(zip(names, ("-15/4", "3/4", "4", "11/8", "1/2")))
    check_solution(list(result.values()), values)
    # D and E alone determine u6 and u11 without the first three parameters.
    last = [r for k, r, _ in rows if k in "DE"]
    assert ranks(last, set(names[3:])) == (32, 34, 30, 32, 32)
    check_solution([result["D"], result["E"]], {k: values[k] for k in names[3:]})
    print("  Solution", values)


def triangle():
    data = load("triangle18.json")
    solved = {}
    for row in data["selected"]:
        eq = {k: Q(a) for k, a in row["equation"].items()}
        pivot = row["pivot"]
        assert set(eq) - set(solved) == {pivot}
        known = sum(solved[k] * a for k, a in eq.items() if k != pivot)
        solved[pivot] = (Q(row["rhs"]) - known) / eq[pivot]
        assert solved[pivot] == Q(row["value"])
    assert set(solved) == {f"S{i}" for i in range(1, 29)}
    assert {a["direction"] for a in data["anchors"]} == set(solved) | {f"H{i}" for i in range(1, 6)}
    print("Triangle rule at 18 points, independent equations", len(solved))


def dt19():
    print("19 -> 18, double triangles")
    data = load("dt19.json")
    parameters = {f"H{i}" for i in range(1, 6)}
    rows = []
    for eq in data["rows"]:
        row = eq["lhs"].copy()
        assert all(data["graphs"][g]["n"] == 19 for g in row)
        if eq["rhs_graph"] is None:
            assert not eq["rhs"]
        else:
            assert data["graphs"][eq["rhs_graph"]]["n"] == 18
        add_scaled(row, {k: Q(v) for k, v in eq["rhs"].items()}, -1)
        rows.append((eq["group"], row, eq["multiplier"]))

    assert Counter(k for k, _, _ in rows) == dict(A=10, B=10, C=12, D=39, E=14, F=10)
    result = project(rows, parameters)
    expected = {"ABCDE": (85, 90, 80, 85, 85), "AFCDE": (85, 90, 80, 85, 85),
                "BF": (20, 20, 18, 19, 20), "ABCDEF": (95, 100, 89, 94, 95)}
    for name, counts in expected.items():
        system = data["systems"][name]
        actual = ranks([r for k, r, _ in rows if k in name], parameters)
        assert actual == counts == (system["rows"], system["upper"], *system["ranks"])
        print(" ", name, "rows, upper coefficients and three ranks", actual)
        if actual[-2] == actual[-1]:
            assert set(system["values"]) == parameters
            check_solution([result[k] for k in name], system["values"])
            print("  Solution", system["values"])
    for group, value in (("B", "-1/16"), ("F", "-5/16")):
        check_solution([result[group]], {"H2": value})


def read_tsv(name):
    with (BASE / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def normalization():
    orders = {r["id"]: int(r["order"]) for r in read_tsv("cusp_126_graphs.tsv")}
    rows = []
    totals = defaultdict(dict)
    sizes = Counter()
    for record in read_tsv("cusp_126_rows.tsv"):
        n = int(record["order"])
        left, right = record["DT equation"].split(" = ")
        row = dict(Counter(left.split(" + ")))
        assert all(orders[k] == n for k in row)
        if right != "0":
            assert orders[right] == n - 1
            row[right] = -1
        block = 19 if n == 19 else 18 if n >= 17 else 16
        sizes[block] += 1
        add_scaled(totals[block], row, Q(record["multiplier"]))
        rows.append(row)
    assert sizes == {19: 6, 18: 65, 16: 55}
    assert totals == {19: {"g16": 4}, 18: {"g16": -4, "g77": -4}, 16: {"g77": 4, "g4": 1}}
    columns = set().union(*rows)
    assert orders["g4"] == 6 and orders["g16"] == 18 and orders["g77"] == 16
    assert (len(rows), rank(rows, columns - {"g4"}), rank(rows, columns)) == (126, 125, 126)
    print("6 to 19 points, signed sums", dict(totals))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that all assertions are checked.")
    dt18()
    triangle()
    dt19()
    normalization()
    print("All local checks passed.")
