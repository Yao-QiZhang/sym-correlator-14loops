# The planar four-point correlator through fourteen loops

At 14 loops the double-triangle (DT) rule leaves 33 free parameters in the
planar four-point correlator. The triangle rule fixes 28 of them. The remaining
**five independent linear combinations of f-graphs** vanish identically in
four dimensions.

We checked the triangle rule for all **35,902,397,439** inequivalent
16-point graphs obtained by contraction, with edge multiplicities taken into account. Every equation holds exactly,
even when we treat the squared distances as independent variables and impose
no Gram determinant identities.

The [data guide](README.md) explains how to read the f-graphs and their coefficients.
[Table II](#table-ii-coefficient-distribution) gives the number of f-graphs with each
coefficient at each loop order. The same numbers are available in [table_ii.tsv](table_ii.tsv).

## The f-graph expansion

At $\ell$ loops the integrand depends on $n=\ell+4$ points. For an f-graph $G$,
let $P$ denote its denominator graph and $N$ its numerator edges, counted with
multiplicity. We use the conventions

$$
 X_{ij}=(x_i-x_j)^2,\qquad
 f_G=\frac{\prod_{ij\in N} X_{ij}}{\prod_{ij\in P} X_{ij}},
$$

$$
 \mathcal F_n=\sum_{[G]}\frac{c_n(G)}{|\mathrm{Aut}(G)|}
 \sum_{\sigma\in S_n}\sigma f_G .
$$

We cancel common factors before drawing the f-graph. Each denominator edge gives
a simple pole. The denominator graph is connected and planar, with the usual
one-loop exception $K_5$. If $d_i$ denominator edges meet at vertex $i$, then
$d_i-4$ numerator edges meet there, so the conformal weight at each point is four.

The sum over $[G]$ counts f-graphs related by relabelling only once.
Dividing by the number of permutations that preserve both the denominator and
the numerator gives each distinct labelling the same coefficient $c_n(G)$.
We normalize the six-point octahedron to $+1$ and solve for the coefficients
over $\mathbb Q$.

## The double-triangle and triangle rules

The DT rule relates the result of pinching the common edge of two adjacent
triangles at $n$ points to a marked cusp at $n-1$ points. Equating coefficients
gives $A_n c_n=B_n c_{n-1}$.
If the pinch produces a nonplanar denominator graph or a multiple pole, the
corresponding lower-point coefficient vanishes and we retain the equation.
Several choices of double triangle can give the same marked cusp, and the
equations for inequivalent cusps can themselves be linearly dependent.

**The square rule follows from the double-triangle rule.** We therefore use it
to reduce the 18-point ansatz before solving the remaining DT equations.
For each reducible f-graph, the square rule expresses its coefficient in terms of
the 17-point data or sets it to zero, leaving the number of free parameters unchanged.

| Step | Result |
|---|---|
| $n=16$ | With only the six-point normalization, the short DT equations leave six free parameters through 16 points. For fixed 15-point coefficients satisfying the lower-point equations, five remain at 16 points. Applying the triangle rule to the original six-parameter family fixes all six. |
| $n=17$ | With the lower-point coefficients fixed as above, the short DT equations leave 16 free parameters. The full DT equations leave five. Requiring a solution at 18 points fixes all five and gives the 13-loop coefficients quoted here. |
| $n=18$ | After applying the square rule, 17,163,073,374 coefficients remain in the ansatz. The DT matrix and its augmented matrix both have rank 17,163,073,341, leaving 33 free parameters. |
| $18\to17$ triangle rule | In $T_{18}c_{18}=2E_{17}c_{17}$, we contract a triangular face at 18 points and an edge at 17 points to obtain the same 16-point graph. Of all the equations, 2,994 depend on the free parameters. Both the coefficient matrix and the augmented matrix have rank 28. |

## Why five coefficients remain free

After the complete triangle calculation, the most general
14-loop solution is

$$
\mathcal F_{18}=\mathcal F_{18}^{(0)}+\sum_{j=1}^5 H_j w_j .
$$

The coefficients in this collection correspond to $\mathcal F_{18}^{(0)}$, obtained
by setting all five $H_j$ to zero. Each $w_j$ is an alternating sum of f-graphs
that satisfies both homogeneous rules. A given f-graph can occur in several such sums.

To construct $w_j$, take the denominator graph $P_j$ specified below and write
$D_j=\prod_{ab\in P_j}X_{ab}$. The ordered lists $A_j$ and $B_j$ select the rows
and columns of the squared-distance matrix $X$. The letters $a,\ldots,r$ label
points $1,\ldots,18$. The order of the labels fixes the sign of each minor.

| $j$ | $A_j$ | $B_j$ | Minor size | Denominator edges | Double triangles | Triangles | $\lvert\mathrm{Aut}(P_j)\rvert$ | Sign $\epsilon_j$ |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 1 | `abcdhijklmqr` | `abdefghmnopq` | 12 | 48 | 48 | 32 | 12 | +1 |
| 2 | `abcdghijklpq` | `adefghlmnopr` | 12 | 48 | 48 | 32 | 4 | −1 |
| 3 | `abcdefghijk` | `fghklmnopqr` | 11 | 47 | 43 | 30 | 2 | −1 |
| 4 | `abcdefhijk` | `ghklmnopqr` | 10 | 46 | 38 | 28 | 8 | +1 |
| 5 | `abcdefglmn` | `cdhijklpqr` | 10 | 46 | 38 | 28 | 2 | +1 |

With these conventions we have

$$
 w_j=\frac{\epsilon_j}{|\mathrm{Aut}(P_j)|}
 \sum_{\sigma\in S_{18}}\sigma\left(\frac{\det X_{A_j,B_j}}{D_j}\right),\qquad X_{aa}=0 .
$$

A vertex of degree five in $P_j$ occurs in one of $A_j,B_j$, a vertex of degree
six in both, and a vertex of degree four in neither. Thus each nonzero term
in the determinant has precisely the numerator factors needed for conformal
weight four at every point. We checked that the denominator graph remains
connected after cancelling common factors.

**Why the DT rule leaves each $w_j$ free.** Consider two triangles sharing the
edge $ck$ in $P_1$, with opposite vertices $d$ and $j$. The determinant terms
containing $X_{ch}X_{kq}$ and $X_{cq}X_{kh}$ occur with opposite signs.
Pinching the common edge identifies $c$ with $k$, so the two products become
equal and their contributions cancel.

For every double triangle in the five denominator graphs, the endpoints of
the common edge both belong to $A_j$ or both belong to $B_j$. Exchanging the
two corresponding column or row assignments reverses the sign of the determinant
term. If the exchange produced $X_{aa}$ for some $a$, the original numerator
would already have cancelled the common edge. Likewise, if the exchange cancelled
an edge incident on an opposite vertex, the original numerator would already
have cancelled the other edge at that vertex. Thus every term in which the
double triangle survives has a partner with the same pinch and opposite sign.

**Why the triangle rule leaves each $w_j$ free.** Each of the 150 triangles
in the five denominator graphs has at least two vertices in $A_j$ or at least
two in $B_j$. To retain all three poles, we set the three corresponding
squared distances to zero in the numerator. Contracting the triangle then
makes two rows or two columns of the determinant identical. We checked that
the rest of the graph remains connected upon removing the triangle vertices,
so every surviving triangle bounds a face. The contribution of each $w_j$
therefore vanishes for every labelled graph obtained by contraction.

**Why the ambiguity vanishes in four dimensions.** Since
$X_{ab}=x_a^2+x_b^2-2x_a\cdot x_b$, the matrix $X$ is a sum of two matrices
of rank at most one and a matrix of rank at most four. Hence its rank is at
most six. All five minors have order at least ten, so each $w_j$ vanishes
identically in four dimensions. The cancellations under the two graphical
rules hold even for independent $X_{ab}$.

**How the five parameters enter individual f-graphs.** For each denominator
$D_j$ we give one example. Read the numerator in pairs of letters. For example,
the first entry begins with `anbe`, which represents $X_{an}X_{be}$.
The last column gives the coefficient of each distinct labelling.

| Denominator | Numerator factors | Coefficient |
|---|---|---|
| 1 | `anbechdphfiajdkqlbmgqorm` | $-1/4+H_1$ |
| 2 | `ambdcgdfgehriajpkhlopnql` | $5/16+H_2$ |
| 3 | `agbkcfdhelfmgohpinjqkr` | $H_1-H_2+H_3$ |
| 4 | `agbkcldhemfnhpiqjokr` | $-2H_1+2H_2-4H_3+H_4$ |
| 5 | `ahbdckdiecfjgllpmrnq` | $-1/16-H_2+H_5$ |

The third f-graph, for example, has coefficient $H_1-H_2+H_3$.
Taken in order, the five coefficients determine $H_1,\ldots,H_5$ successively.
The matrix of coefficients of the $H_j$ is lower triangular with unit diagonal,
which proves that the five $w_j$ are linearly independent.

For each $P_j$ the successive groups of letters list the neighbours of
$a,\ldots,r$, respectively. Each edge appears at both endpoints.

1. `bcdefg,aghijc,abjkd,acklme,admnf,aenog,afohb,bgopqi,bhqrj,birkc,cjrld,dkrqm,dlqpne,empof,fnphg,honmq,hpmlri,iqlkj`
2. `bcdefg,aghic,abijd,acjkle,adlmf,aemng,afnohb,bgopqi,bhqjc,ciqkd,djqpl,dkprme,elrnf,fmrog,gnrph,horlkq,hpkji,lponm`
3. `bcdef,afghc,abhid,acije,adjkf,aeklgb,bflmnh,bgnoic,chojd,dipke,ejpqlf,fkqmg,glqrn,gmroh,hnrpi,jorqk,kprml,mqpon`
4. `bcdef,afghc,abhid,acije,adjkf,aeklb,blmnh,bgnoic,chojd,dipke,ejpqlf,fkqmg,glqrn,gmroh,hnrpi,jorqk,kprml,mqpon`
5. `bcdef,afghc,abhijd,acjkle,adlmf,aemgb,bfmno,bopic,chpqj,ciqkd,djqrl,dkrnme,elngf,gmlro,gnph,horqi,iprkj,kqpnl`

## Table II. Coefficient distribution

We count each f-graph once up to relabelling and quote the coefficient of a
single labelling. **Distinct coefficient** counts the different nonzero values
of that coefficient. Through 13 loops we include all f-graphs, even those with
zero coefficient. At 14 loops we set $H_1=\cdots=H_5=0$.
We write NA for counts that have yet to be determined.

| Loops | Points | Total graphs | Zero | Total nonzero | Distinct coefficient |
|---:|---:|---:|---:|---:|---:|
| 1 | 5 | 1 | 0 | 1 | 1 |
| 2 | 6 | 1 | 0 | 1 | 1 |
| 3 | 7 | 1 | 0 | 1 | 1 |
| 4 | 8 | 3 | 0 | 3 | 2 |
| 5 | 9 | 7 | 0 | 7 | 2 |
| 6 | 10 | 36 | 10 | 26 | 3 |
| 7 | 11 | 220 | 93 | 127 | 3 |
| 8 | 12 | 2,707 | 1,647 | 1,060 | 8 |
| 9 | 13 | 42,979 | 32,454 | 10,525 | 9 |
| 10 | 14 | 898,353 | 761,920 | 136,433 | 23 |
| 11 | 15 | 22,024,902 | 19,976,640 | 2,048,262 | 28 |
| 12 | 16 | 619,981,403 | 584,477,668 | 35,503,735 | 68 |
| 13 | 17 | 19,621,581,236 | 18,924,775,777 | 696,805,459 | 82 |
| 14 | 18 | NA | NA | 15,453,410,174 | 201 |

### Counting f-graphs with the square rule

The direct sector consists of the f-graphs to which the square rule does
not apply. The SQ sector consists of those that admit at least one reduction.

| Loops | Direct f-graphs | Direct nonzero | SQ f-graphs | SQ nonzero |
|---:|---:|---:|---:|---:|
| 13 | 600,843,575 | 142,541,484 | 19,020,737,661 | 554,263,975 |
| 14 | 17,163,073,374 | 3,420,850,498 | NA | 12,032,559,676 |

At 14 loops each direct f-graph corresponds to one column of the 18-point
DT matrix after applying the square rule. Of these f-graphs, 13,742,222,876
have zero coefficient. We counted only the nonzero f-graphs in the SQ sector,
so the total number of SQ f-graphs and the overall number of zeros remain unknown.

To count the full basis through 13 loops, we first enumerate the allowed
denominator graphs, counting different planar drawings of the same graph
only once. We then attach $d_i-4$ numerator edges at each vertex $i$, allowing
repeated factors but excluding pairs already joined by a denominator edge.
We identify numerators related by a symmetry of the denominator graph.
This counts every allowed f-graph even when all coefficients for a given
denominator vanish.

Consider a four-valent vertex $v$ whose neighbours form a square $abcd$,
with neither diagonal present in the denominator and with the rest of the
graph connected. Remove $v$ and its four incident edges and insert the
two diagonals in the denominator. If neither diagonal cancels a numerator
factor, the original coefficient vanishes. Otherwise it equals the
coefficient of the resulting lower-loop f-graph.

To recover the nonzero contributions, we reverse this operation starting
from lower-loop f-graphs with nonzero coefficients. Several insertions can
give the same f-graph. We count it once, identifying equivalent choices of
the central vertex under symmetries that preserve both numerator and denominator.

**Symmetry factors.** As an independent check on the distribution of coefficients,
we can sum over all insertion sites on one labelling of each lower-loop
f-graph $L$. In each resulting f-graph $U$, select $t(U)$ allowed central
vertices by a criterion independent of the labelling. Keep an insertion
if the new vertex belongs to this set and assign it the weight

$$
 \frac{|\mathrm{Aut}(U)|}{|\mathrm{Aut}(L)| t(U)}.
$$

For a given central vertex, the symmetries of $L$ preserving the insertion
site correspond to the symmetries of $U$ fixing that vertex. Summing over
equivalent sites therefore gives the number of equivalent central vertices
divided by $t(U)$. Summing over all inequivalent choices gives one for each
f-graph $U$. For successive insertions the symmetry factors of the intermediate
f-graphs cancel.

### Number of f-graphs with each coefficient

| Coefficient | 1 loop | 2 loops | 3 loops | 4 loops | 5 loops | 6 loops | 7 loops | 8 loops | 9 loops | 10 loops | 11 loops | 12 loops | 13 loops | 14 loops |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 132 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 |
| 42 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 |
| 28 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 |
| 25 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 |
| 16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 |
| 14 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 1 | 9 | 49 | 406 |
| 12 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 |
| 10 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 12 |
| 19/2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 |
| 8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 4 |
| 15/2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 12 |
| 29/4 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 |
| 7 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 23 |
| 27/4 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 |
| 25/4 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 |
| 49/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 26 |
| 6 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 29 |
| 23/4 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 12 |
| 45/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 |
| 11/2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3 | 37 |
| 43/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 |
| 21/4 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 12 |
| 83/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 |
| 41/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3 |
| 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 15 | 194 | 2,320 | 26,723 |
| 39/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 13 |
| 19/4 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 38 |
| 75/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 |
| 37/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 20 |
| 9/2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 4 | 197 |
| 71/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 |
| 35/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3 | 154 |
| 69/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3 |
| 17/4 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 | 29 | 594 |
| 67/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3 |
| 33/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3 | 52 | 701 |
| 65/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 5 |
| 4 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 8 | 88 | 889 | 9,631 |
| 63/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 |
| 31/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 7 | 237 |
| 61/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 12 |
| 15/4 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 | 43 | 948 |
| 59/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 10 |
| 29/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3 | 255 |
| 57/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 20 |
| 7/2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3 | 129 | 2,900 |
| 55/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 11 |
| 27/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 19 | 766 |
| 53/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 49 |
| 13/4 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3 | 111 | 2,481 |
| 51/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 17 |
| 25/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 6 | 73 | 1,355 |
| 49/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 56 |
| 3 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3 | 33 | 616 | 11,741 |
| 47/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 53 |
| 23/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 5 | 114 | 2,474 |
| 45/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 75 |
| 11/4 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 30 | 691 | 13,254 |
| 43/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 89 |
| 21/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 6 | 151 | 3,593 |
| 41/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 197 |
| 5/2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3 | 24 | 338 | 4,933 | 74,969 |
| 39/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 170 |
| 19/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 12 | 357 | 8,301 |
| 37/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 208 |
| 9/4 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 13 | 280 | 5,025 | 81,979 |
| 35/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 229 |
| 17/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 6 | 342 | 11,217 |
| 33/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 490 |
| 2 | 0 | 0 | 0 | 0 | 0 | 1 | 1 | 8 | 40 | 306 | 2,631 | 26,524 | 290,535 | 3,364,077 |
| 31/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 580 |
| 15/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 14 | 735 | 24,689 |
| 29/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 832 |
| 7/4 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 5 | 75 | 1,355 | 21,451 | 334,344 |
| 27/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1,295 |
| 13/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 70 | 2,771 | 77,595 |
| 25/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1,895 |
| 3/2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 61 | 1,368 | 23,703 | 354,893 | 4,979,604 |
| 23/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3,126 |
| 11/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 78 | 4,336 | 148,217 |
| 21/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 5,327 |
| 5/4 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 8 | 240 | 5,796 | 116,565 | 2,113,249 |
| 19/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 9,053 |
| 9/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 314 | 16,978 | 566,819 |
| 17/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 15,856 |
| 1 | 1 | 1 | 1 | 2 | 5 | 15 | 70 | 472 | 4,013 | 39,649 | 422,353 | 4,715,081 | 54,363,996 | 642,642,262 |
| 15/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 55,953 |
| 7/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2,985 | 139,565 | 4,246,030 |
| 13/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 87,111 |
| 3/4 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 278 | 9,830 | 247,553 | 5,069,418 | 92,870,418 |
| 11/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 174,057 |
| 5/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 6,618 | 397,797 | 14,223,852 |
| 9/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 490,509 |
| 1/2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 78 | 1,289 | 25,603 | 448,236 | 7,496,410 | 120,702,775 | 1,897,881,266 |
| 7/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1,614,028 |
| 3/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 41,362 | 3,085,192 | 127,405,923 |
| 5/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 5,245,036 |
| 1/4 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2,717 | 141,343 | 4,766,337 | 128,151,481 | 3,027,433,602 |
| 3/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 23,564,323 |
| 1/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 428,464 | 35,723,793 | 1,730,793,050 |
| 1/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 146,303,384 |
| 0 | 0 | 0 | 0 | 0 | 0 | 10 | 93 | 1,647 | 32,454 | 761,920 | 19,976,640 | 584,477,668 | 18,924,775,777 | NA |
| -1/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 146,304,619 |
| -1/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 428,118 | 35,721,415 | 1,730,737,206 |
| -3/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 23,562,938 |
| -1/4 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2,714 | 141,393 | 4,769,077 | 128,194,909 | 3,027,923,094 |
| -5/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 5,244,246 |
| -3/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 41,252 | 3,084,507 | 127,408,970 |
| -7/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1,613,761 |
| -1/2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 63 | 1,240 | 25,030 | 444,432 | 7,467,462 | 120,527,605 | 1,896,912,876 |
| -9/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 490,094 |
| -5/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 6,630 | 398,455 | 14,237,149 |
| -11/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 174,254 |
| -3/4 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 281 | 9,834 | 247,461 | 5,063,302 | 92,786,265 |
| -13/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 86,911 |
| -7/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2,938 | 139,687 | 4,250,540 |
| -15/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 55,847 |
| -1 | 0 | 0 | 0 | 1 | 2 | 10 | 56 | 434 | 3,906 | 39,300 | 421,022 | 4,709,533 | 54,336,734 | 642,472,853 |
| -17/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 16,016 |
| -9/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 285 | 16,149 | 553,980 |
| -19/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 9,182 |
| -5/4 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 10 | 240 | 5,852 | 117,915 | 2,129,383 |
| -21/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 5,246 |
| -11/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 70 | 4,198 | 145,751 |
| -23/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3,048 |
| -3/2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3 | 21 | 268 | 2,896 | 34,040 | 413,909 | 5,274,024 |
| -25/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1,977 |
| -13/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 71 | 2,719 | 75,684 |
| -27/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1,314 |
| -7/4 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 15 | 657 | 15,638 | 293,082 |
| -29/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 764 |
| -15/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 20 | 740 | 23,949 |
| -31/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 557 |
| -2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 14 | 184 | 2,181 | 25,182 | 289,899 | 3,391,532 |
| -33/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 476 |
| -17/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 29 | 646 | 14,883 |
| -35/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 258 |
| -9/4 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3 | 41 | 544 | 7,254 | 99,278 |
| -37/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 177 |
| -19/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 8 | 285 | 7,528 |
| -39/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 118 |
| -5/2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 21 | 359 | 5,375 | 78,645 |
| -41/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 143 |
| -21/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 9 | 217 | 4,776 |
| -43/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 77 |
| -11/4 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 41 | 945 | 16,497 |
| -45/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 65 |
| -23/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 18 | 1,210 |
| -47/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 43 |
| -3 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3 | 52 | 1,096 | 19,137 |
| -49/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 45 |
| -25/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 7 | 625 |
| -51/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 18 |
| -13/4 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 56 | 1,601 |
| -53/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 17 |
| -27/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 | 29 | 852 |
| -55/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 52 |
| -7/2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 5 | 175 | 3,755 |
| -57/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 31 |
| -29/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 6 | 299 |
| -59/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 11 |
| -15/4 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 | 53 | 1,210 |
| -61/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 7 |
| -31/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 137 |
| -63/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 10 |
| -4 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 8 | 229 | 4,760 |
| -65/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 20 |
| -33/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 6 | 239 |
| -67/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3 |
| -17/4 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 8 | 93 | 1,394 |
| -69/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 23 |
| -35/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 9 | 254 |
| -9/2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3 | 32 | 562 |
| -73/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 4 |
| -37/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 22 |
| -75/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 6 |
| -19/4 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 4 | 73 |
| -77/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 9 |
| -39/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 18 |
| -79/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 5 |
| -5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 1 | 8 | 42 | 328 | 2,867 | 28,955 |
| -81/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 |
| -41/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 5 |
| -21/4 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 10 |
| -85/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3 |
| -43/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 |
| -11/2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 29 |
| -45/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 9 |
| -47/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 |
| -6 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3 | 37 |
| -97/16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 4 |
| -49/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 6 |
| -25/4 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3 |
| -13/2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 |
| -53/8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3 |
| -7 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 27 |
| -15/2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 |
| -8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 |
| -9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3 |
| -10 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 11 | 159 |
| -14 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 15 | 221 |
| -42 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 1 | 10 |
