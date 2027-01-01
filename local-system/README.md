# Fixing the five 13-loop coefficients with 14-loop double triangles

[system.json](system.json) gives 66 complete double-triangle equations from 14 to 13 loops (18 to 17 points). They determine the five coefficients left free by the 13-loop double-triangle bootstrap. The three graphs $g_1,g_2,g_3$ have no double triangle. The other two parameters $u_6,u_{11}$ are the coefficients of the graphs with six and eleven numerator factors specified in `parameters`.

## Reproduce the elimination

From the repository root, run

```sh
python3 local-system/verify.py
```

This needs only the Python standard library and the small JSON file. [verify.py](verify.py) eliminates the 69 unknown 14-loop coefficients by rational row operations, then repeats the projection using the supplied multipliers. The 14-loop matrix has rank 61. Its five independent row relations give the following constraints.

| Group | Equations | 14-loop graphs | Rank | Constraint |
|:---:|---:|---:|---:|:---|
| A | 15 | 17 | 14 | $c(g_1)=-15/4$ |
| B | 12 | 12 | 11 | $c(g_2)=3/4$ |
| C | 7 | 6 | 6 | $c(g_3)=4$ |
| D | 22 | 25 | 21 | $u_6-u_{11}=7/8$ |
| E | 10 | 9 | 9 | $u_{11}/2=1/4$ |

Thus $(c(g_1),c(g_2),c(g_3),u_6,u_{11})=(-15/4,3/4,4,11/8,1/2)$. The script also constructs one solution for the 69 upper coefficients and substitutes it into every equation. Eight directions in these upper coefficients remain free **within this subset**.

## Read the equations

The files use the same normalization as the [f-graph expansion](../BOOTSTRAP.md#the-f-graph-expansion). Each distinct labelling occurs once. A pair `ab` denotes a factor of $x_{ab}^2$ in the denominator (`den`) or numerator (`num`). Repeated pairs give powers. Vertices run from `a` to `q` at 17 points and to `r` at 18 points. Labels are local to each record.

- `parameters` gives the five 17-point graphs in the order above.
- `graphs17` gives the 23 lower graphs that occur on the right. Each `affine` array lists the constant followed by the five slopes in parameter order, as exact rational strings. These expressions are inputs from the 13-loop solution. We restrict its five homogeneous directions to the listed graphs and express them in the coordinates above. The constant term is the coefficient at zero values of all five parameters.
- `graphs18` gives the 69 upper graphs. A single ID denotes the same coefficient throughout.
- `equations` gives each marked image, including the extra propagator between the two tips after cancellation of common factors. The first letter of `cusp` is the pinched vertex and the last two are the unordered tips. The entries of `lhs` multiply the indicated 14-loop coefficients. The `rhs` is a lower graph ID, or `null` for a structural zero outside the planar ansatz. All 26 such equations are included.

For example, row `A01` reads $c(U01)+c(U02)=c(L01)=c(g_1)$. Multiply each row in a group by its `multiplier` and sum. Every upper coefficient cancels. For group E this leaves

$$
0=c(L20)+c(L21)+c(L22)+c(L23)=-1/8-1/8+0+u_{11}/2.
$$

## Check the planar preimages

With NetworkX installed, run

```sh
python3 local-system/verify.py --graphs
```

[check_graphs.py](check_graphs.py) removes one propagator between the tips and splits the marked vertex into the two ends of the common edge. For each remaining vertex it distributes the incident power $w$ over both ends in every integer pair $(u,v)$ with $u+v=w$ and $u,v\leq 1$. In particular, a zero power can split into a propagator and a cancelling numerator. The check imposes net valency four, connectivity and planarity of the denominator, matches the signed graphs up to relabelling, and divides the ordered counts by two for exchange of the ends.

The calculation tests extension of the given 13-loop family to these 66 equations. The [full bootstrap](../BOOTSTRAP.md) separately checks existence at 14 loops.
