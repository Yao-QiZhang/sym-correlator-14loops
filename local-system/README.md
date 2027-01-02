# Local systems in Appendix A.3

Run the following command from the repository root to check all four systems over the rationals.

```sh
python3 -B local-system/verify_all.py
```

[verify_all.py](verify_all.py) uses only the Python standard library. It takes the equations, the affine coefficients at lower points and the projected triangle rows as input. No coefficient archive is needed. The checks cover the local linear algebra. The graph search and full bootstrap are separate calculations.

| System | Data | Result |
|---|---|---|
| Double triangles from 18 to 17 points | [66 equations](system.json) | Five parameters fixed. Groups D and E alone fix $u_6$ and $u_{11}$ in 32 equations. |
| Triangle rule at 18 points | [28 projected equations](triangle18.json) | 28 independent constraints leave the five Gram directions free. |
| Double triangles from 19 to 18 points | [95 distinct equations](dt19.json) | Two sets of 85 equations give incompatible values of $H_2$. |
| Normalization from 19 down to 6 points | [126 equations](cusp_126_rows.tsv) and [graphs](cusp_126_graphs.tsv) | The six-point coefficient must vanish. |

## Fixing the five 13-loop coefficients with 14-loop double triangles

[system.json](system.json) gives 66 complete double-triangle equations from 14 to 13 loops (18 to 17 points). They determine the five coefficients left free by the 13-loop double-triangle bootstrap. The three graphs $g_1,g_2,g_3$ have no double triangle. The other two parameters $u_6,u_{11}$ are the coefficients of the graphs with six and eleven numerator factors specified in `parameters`.

### Reproduce the elimination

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

### Read the equations

The files use the same normalization as the [f-graph expansion](../BOOTSTRAP.md#the-f-graph-expansion). Each distinct labelling occurs once. A pair `ab` denotes a factor of $x_{ab}^2$ in the denominator (`den`) or numerator (`num`). Repeated pairs give powers. Vertices run from `a` to `q` at 17 points and to `r` at 18 points. Labels are local to each record.

- `parameters` gives the five 17-point graphs in the order above.
- `graphs17` gives the 23 lower graphs that occur on the right. Each `affine` array lists the constant followed by the five slopes in parameter order, as exact rational strings. These expressions are inputs from the 13-loop solution. We restrict its five homogeneous directions to the listed graphs and express them in the coordinates above. The constant term is the coefficient at zero values of all five parameters.
- `graphs18` gives the 69 upper graphs. A single ID denotes the same coefficient throughout.
- `equations` gives each marked image, including the extra propagator between the two tips after cancellation of common factors. The first letter of `cusp` is the pinched vertex and the last two are the unordered tips. The entries of `lhs` multiply the indicated 14-loop coefficients. The `rhs` is a lower graph ID, or `null` for a structural zero outside the planar ansatz. All 26 such equations are included.

For example, row `A01` reads $c(U01)+c(U02)=c(L01)=c(g_1)$. Multiply each row in a group by its `multiplier` and sum. Every upper coefficient cancels. For group E this leaves

$$
0=c(L20)+c(L21)+c(L22)+c(L23)=-1/8-1/8+0+u_{11}/2.
$$

### Check the planar preimages

With NetworkX installed, run

```sh
python3 local-system/verify.py --graphs
```

[check_graphs.py](check_graphs.py) removes one propagator between the tips and splits the marked vertex into the two ends of the common edge. For each remaining vertex it distributes the incident power $w$ over both ends in every integer pair $(u,v)$ with $u+v=w$ and $u,v\leq 1$. In particular, a zero power can split into a propagator and a cancelling numerator. The check imposes net valency four, connectivity and planarity of the denominator, matches the signed graphs up to relabelling, and divides the ordered counts by two for exchange of the ends.

The calculation tests extension of the given 13-loop family to these 66 equations. The [full bootstrap](../BOOTSTRAP.md) separately checks existence at 14 loops.

## Triangle rule at 18 points

[triangle18.json](triangle18.json) gives 28 independent rows selected from the 2,994 equations that depend on the parameters. Each row has already been projected onto the 33-parameter solution of the double-triangle rule. The entries in `equation` multiply the indicated $S_j$ and their sum equals `rhs`. Each row introduces one new `pivot` in the listed order. The script solves for it and checks `value`. No $H_\alpha$ occurs in these rows.

The `anchors` give the affine coefficients of graphs defining the 33 coordinates. Consecutive pairs of letters encode edges. Where `positive` contains commas, the entries give the neighbors of successive vertices. Each triple in `faces` marks a triangle of the example source graph. The selected rows suffice for the rank calculation here. Checking the full triangle rule requires the other equations as well.

## Double triangles from 19 to 18 points

[dt19.json](dt19.json) uses one-based vertex pairs for poles and numerators. The first entry of `cusp` is the center in the marked `target`. Equate the weighted sum of the upper coefficients in `lhs` to the affine function of $H_1,\ldots,H_5$ in `rhs`. Missing terms are zero. A null `rhs_graph` denotes a structural zero. Multiplying the rows in each group by `multiplier` and summing eliminates the upper coefficients.

The two systems share groups A, C, D and E (75 rows). B and F each add ten rows. B gives $H_2=-1/16$ and F gives $H_2=-5/16$. The last two columns show why each system has a solution on its own and why their union is inconsistent.

| Groups | Rows | Upper coefficients | Upper rank | Rank including $H_\alpha$ | Augmented rank |
|---|---:|---:|---:|---:|---:|
| ABCDE | 85 | 90 | 80 | 85 | 85 |
| AFCDE | 85 | 90 | 80 | 85 | 85 |
| BF | 20 | 20 | 18 | 19 | 20 |
| ABCDEF | 95 | 100 | 89 | 94 | 95 |

## Normalization from 19 down to 6 points

[cusp_126_rows.tsv](cusp_126_rows.tsv) lists the equations and their multipliers. [cusp_126_graphs.tsv](cusp_126_graphs.tsv) lists the corresponding graphs. Vertex and row indices start at zero. Graph identifiers are local to these files. The coefficients $c_1^{(6)},c_\star,c_\circ$ are `g4`, `g16` and `g77`, respectively. The five upper coefficients of the six equations in section 4 are `g104`, `g103`, `g105`, `g109` and `g124` in order.

The signed sums of the blocks of 6, 65 and 55 rows give $4c_\star=0$, $-4c_\star-4c_\circ=0$ and $4c_\circ+c_1^{(6)}=0$. The rank is 125 with the six-point column removed and 126 with it included. Any nonzero six-point normalization is therefore inconsistent with these equations.
