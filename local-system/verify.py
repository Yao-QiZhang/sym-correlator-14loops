"""Solve the 14 -> 13 loop local double-triangle system over the rationals."""
import argparse
from fractions import Fraction as Q
import json
from pathlib import Path


def require(condition, message):
    if not condition:
        raise ValueError(message)


def reduce_rows(rows, ncols):
    """Eliminate the first ncols columns, applying each operation to the RHS."""
    mat = [list(map(Q, row)) for row in rows]
    rank = 0
    for j in range(ncols):
        pivot = next((i for i in range(rank, len(mat)) if mat[i][j]), None)
        if pivot is None:
            continue
        mat[rank], mat[pivot] = mat[pivot], mat[rank]
        pivot_row = mat[rank]
        mat[rank] = [x / pivot_row[j] for x in pivot_row]
        for i, row in enumerate(mat):
            if i != rank and row[j]:
                mat[i] = [x - row[j] * y for x, y in zip(row, mat[rank])]
        rank += 1
    return rank, mat


def solve(data):
    names = [p["name"] for p in data["parameters"]]
    upper = [g["id"] for g in data["graphs18"]]
    lower = {g["id"]: list(map(Q, g["affine"])) for g in data["graphs17"]}
    p, n = len(names), len(upper)
    require(len(set(names)) == p == 5 and len(set(upper)) == n == 69, "columns")
    require(len(lower) == len(data["graphs17"]) == 23, "lower graphs")
    require(all(len(a) == p + 1 for a in lower.values()), "affine data")
    lower[None] = [Q(0)] * (1 + p)

    # Each row is [A | b | B] for A x = b + B p.
    equations = data["equations"]
    require(len({e["row"] for e in equations}) == len(equations) == 66, "rows")
    require({e["rhs"] for e in equations} == set(lower), "right-hand sides")
    rows, combinations = [], {}
    for e in equations:
        lhs = e["lhs"]
        require(lhs and set(lhs) <= set(upper), e["row"])
        require(all(type(w) is int and w > 0 for w in lhs.values()), e["row"])
        row = [lhs.get(u, 0) for u in upper] + lower[e["rhs"]]
        rows.append(row)
        group = e["row"][0]
        sums = combinations.setdefault(group, [Q(0)] * len(row))
        for j, value in enumerate(row):
            sums[j] += e["multiplier"] * value

    # First eliminate from the raw equations, without the supplied multipliers.
    rank, mat = reduce_rows(rows, n)
    require(rank == 61, "14-loop rank")
    print(f"{len(rows)} equations, {n} upper coefficients, rank {rank}")
    relations = [row[n:] for row in mat[rank:]]
    # Check the five short linear combinations independently.
    require(set(combinations) == set("ABCDE"), "equation groups")
    for name, row in combinations.items():
        require(not any(row[:n]), f"{name} did not cancel all upper coefficients")
        print(f"{name}: [constant, {', '.join(names)}] =", *row[n:])

    def parameters(affine):
        rank, rref = reduce_rows([r[1:] + [-r[0]] for r in affine], p)
        require(len(rref) == rank == p, "projected rank")
        return [r[-1] for r in rref]

    answer = parameters(relations)
    require(answer == parameters([r[n:] for r in combinations.values()]), "projection")
    # Set the free upper coefficients to zero and check every original equation.
    def rhs(row):
        return row[n] + sum(c * v for c, v in zip(row[n+1:], answer))

    x = [Q(0)] * n
    for row in mat[:rank]:
        x[next(i for i, a in enumerate(row[:n]) if a)] = rhs(row)
    require(all(sum(a * v for a, v in zip(row, x)) == rhs(row) for row in rows), "residual")
    print("Projected rank 5. All 66 residuals vanish.")
    print(", ".join(f"{name} = {value}" for name, value in zip(names, answer)))
    return answer


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--graphs", action="store_true",
                        help="reconstruct all planar preimages (requires NetworkX)")
    args = parser.parse_args()
    data = json.loads(Path(__file__).with_name("system.json").read_text(encoding="utf-8"))
    solve(data)
    if args.graphs:
        from check_graphs import check
        check(data)
