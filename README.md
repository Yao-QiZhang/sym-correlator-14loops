# Planar four-point correlator through fourteen loops

This repository contains the [bootstrap results](BOOTSTRAP.md), the
[coefficient distribution](table_ii.tsv) and Python, C++ and Mathematica readers.
The [full f-graph archive](https://github.com/Yao-QiZhang/sym-correlator-14loops/releases/tag/v1.0.0) is available from GitHub Releases.

The [coefficient table](BOOTSTRAP.md#table-ii-coefficient-distribution) counts
all planar f-graphs at 1–13 loops, including those with zero coefficient,
and the 15,453,410,174 nonzero f-graphs at 14 loops.

The [14-to-13-loop local system](local-system/) fixes the five remaining
13-loop parameters using 66 double-triangle equations. The exact elimination
can be reproduced without downloading the archive.
[All four local systems in Appendix A.3](local-system/README.md) can be checked
with `python3 -B local-system/verify_all.py` using only the Python standard library.

At 14 loops the double-triangle rule leaves 33 free parameters and the triangle
rule fixes 28 of them. We choose $H_1=\cdots=H_5=0$ for the
[five remaining directions](BOOTSTRAP.md#why-five-coefficients-remain-free),
which vanish identically in four dimensions.

## Download the f-graphs

From the directory containing `correlator.py`, run

```sh
python3 -B download.py
```

The script downloads the 62 parts of [release v1.0.0](https://github.com/Yao-QiZhang/sym-correlator-14loops/releases/tag/v1.0.0) and assembles
`local_data/correlator.fgz` (5,196,317,782 bytes, 4.84 GiB). It checks each
part and the complete file against [SHA256SUMS](SHA256SUMS). If interrupted,
run the same command again. It reuses verified parts. Only the Python standard
library is required for the download.

If you downloaded all 62 parts by hand, place them in the same directory
as `correlator.py` and run the following on macOS or Linux with an empty
`local_data` directory.

```sh
mkdir -p local_data
cat correlator.fgz.part[0-9][0-9][0-9] > local_data/correlator.fgz
```

## Read the coefficient distribution

Run this command from the repository root. It reads `table_ii.tsv` directly
and works without the archive. Replace `14` with any loop order from 1 to 13
to see the corresponding distribution.

```sh
python3 -B correlator.py histogram 14
```

## Read individual f-graphs

The following examples require `local_data/correlator.fgz`. To check the
assembled file and the individual data streams, run

```sh
echo '7c84f01590390eb76032487e4507c9a19b1757f17c75d0e90f0ddaa6a5b137bb  local_data/correlator.fgz' | shasum -a 256 -c -
python3 -B correlator.py verify
```

On Linux, you can replace `shasum -a 256` with `sha256sum`.

Run from this directory. Use Python 3.14 or Python 3.10–3.13 with system libzstd.

```sh
python3 -B correlator.py export 13 --include-zero --limit 20
python3 -B correlator.py export 14 --sector wheels --limit 20
python3 -B correlator.py export 14 --sector direct --mu 6 --limit 20
```

The default export skips zeros. Through loop 13 use `--include-zero` to include all graphs. The default output includes only 10 f-graphs. Use `--limit 0` to remove this restriction. At $L=13,14$ `--sector direct` selects the f-graphs that do not require reconstruction via the square rule and `--sector wheels` selects the f-graphs reconstructed via the square rule. `--mu` counts numerator edges with multiplicity. For direct 14-loop lookups with a fixed `--mu`, `--start` and `--stop` restrict the query to a half-open range of palette blocks.

A TSV row gives the coefficient, denominator and numerator. Each pair of letters denotes an edge, with `a` for vertex 1, `b` for vertex 2 and so on. Repeated pairs are powers, and `-` denotes an empty numerator. Common factors have already been cancelled. The denominator degree minus the numerator degree is four at each vertex.

In Wolfram Language, start in this directory.

```wl
Get["correlator_tools.m"]
CorrelatorTerms[14, 5]
CorrelatorTerms[13, 5, IncludeZeroGraphs -> True]
```

The result is a list of triples `{coefficient, denominatorPairs, numeratorPairs}` with one-based vertex labels. Set `CorrelatorPython` to an absolute interpreter path if needed.

## Scan the SQ sector

The bulk reader needs a C++17 compiler and libzstd with headers. It builds a temporary
executable, reads compressed frames from the archive and holds lower coefficients in
memory. Counts use parallel workers. TSV output is ordered and uses one worker.

```sh
python3 -B correlator.py sq 13 --count --include-zero --jobs 4
python3 -B correlator.py sq 14 --count --jobs 4
```

At 13 loops, omit `--include-zero` for the faster nonzero scan. Without `--count` these
commands with one worker write the entire SQ sector to standard output. A complete
text export can exceed the available disk space. Stream to a consumer or take a
finite prefix with `export`. The order of graphs is internal to the encoding.

## Representation

We group f-graphs by their denominators. If $d_i$ denominator edges meet at vertex $i$,
then exactly $d_i-4$ numerator edges must meet there, counting multiplicities. This
ensures conformal weight four at every vertex. After cancelling common factors, a
numerator edge can only join two vertices that share no denominator edge. We count
f-graphs related by a relabelling of the vertices only once.

At 1–11 loops, each f-graph is listed with its coefficient. At 12 loops and in the
13-loop direct sector, we give all denominators and specify the nonzero coefficients.
Every other allowed numerator on these denominators has coefficient zero. In the
14-loop direct sector, we give only the f-graphs with nonzero coefficients.

**The square rule.** Consider a four-valent vertex $v$ whose neighbours $a,b,c,d$
form a square in cyclic order, with neither diagonal present in the denominator.
We require the graph outside these five vertices to be connected. To reduce the
loop order by one, remove $v$ and its four incident edges, then insert the two
diagonals in the denominator. In terms of the corresponding integrands, this gives

$$
f_{G'} = f_G \,
\frac{x_{av}^2 x_{bv}^2 x_{cv}^2 x_{dv}^2}{x_{ac}^2 x_{bd}^2}.
$$

If neither diagonal cancels a numerator factor, the coefficient of $G$ vanishes.
Otherwise $G$ inherits the coefficient of the lower-loop f-graph $G'$.
For example, if the numerator contains $(x_{ac}^2)^2$, one factor of $x_{ac}^2$
survives the reduction.

At 13 loops we use this reduction to recover the full SQ sector, including zeros.
To generate only nonzero f-graphs, we reverse the operation. We insert a central
four-valent vertex into a square face or a pair of adjacent triangular faces.
At 14 loops this requires either one insertion into a 13-loop direct f-graph or
two successive insertions into a 12-loop f-graph. Each resulting f-graph is counted
once, even if several insertions give the same graph.

`python3 -B correlator.py list` shows the archive streams.
`python3 -B correlator.py verify` reads the compressed data and checks integrity.
