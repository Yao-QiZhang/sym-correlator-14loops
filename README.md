# Planar sYM four-point correlator f-graphs through 13 loops

Companion tools, solution-space certificates, and documentation for the Zenodo archive of non-vanishing planar $f$-graph contributions to the four-point half-BPS stress-tensor correlator in $\mathcal{N}=4$ super Yang–Mills theory through thirteen loops ($n = \ell + 4 = 17$ points).

The data archive extends the twelve-loop database of Bourjaily, He, Shi, and Tang ([arXiv:2503.15593](https://arxiv.org/abs/2503.15593)) in a drop-in compatible format.

## Zenodo data archive

- **DOI**: [`10.5281/zenodo.25557853`](https://doi.org/10.5281/zenodo.25557853)
- **Archive file**: `correlator_13loops_zenodo.zip` (`6,511,794,018` bytes, `6.065 GiB`)
- **Outer SHA-256**: `e7dcacbaaad7bdad1b2ded9dbb1275fde479b69c3fba2145153d0990da9bdb87`
- **Member checksums**: [`SHA256SUMS.txt`](./SHA256SUMS.txt) (86 internal files, including 75 Wolfram-compressed contribution shards for $\ell = 1,\dots,13$)

Because the compressed contribution files total `6.065 GiB`, the bulk `local_data/` shards are hosted on Zenodo while this repository tracks the Mathematica and Python streaming readers, the complete $\ell = 1,\dots,13$ coefficient census, and the explicit seventeen-point kernel and boundary certificates.

## Download and verify

Fetch `correlator_13loops_zenodo.zip` from Zenodo into this directory (or let `download_zenodo.py` stream it), verify the outer and per-shard `SHA-256` digests, and unpack `local_data/` in place:

```sh
python3 download_zenodo.py
```

If you already downloaded `correlator_13loops_zenodo.zip` manually:

```sh
python3 download_zenodo.py --archive /path/to/correlator_13loops_zenodo.zip
```

## Census through 13 loops

Normalized to $c_6(A_3) = 1$ at two loops ($n = 6$), each planar $f$-graph on $n = \ell + 4$ vertices is a symmetric multigraph of net conformal weight $4$ per vertex whose positive-degree edges (denominator propagators) form a simple connected planar graph of minimum degree at least $4$, and whose negative-degree edges (numerator factors) may carry multiplicity.

| Loop $\ell$ | Points $n$ | Planar $f$-graphs $\|\mathcal{G}_n\|$ | Contributing ($c_n \neq 0$) | Fraction non-zero | Distinct values ($c_n \neq 0$) |
| --- | --- | ---: | ---: | ---: | ---: |
| 1 | 5 | 1 | 1 | 100.00% | 1 |
| 2 | 6 | 1 | 1 | 100.00% | 1 |
| 3 | 7 | 1 | 1 | 100.00% | 1 |
| 4 | 8 | 3 | 3 | 100.00% | 2 |
| 5 | 9 | 7 | 7 | 100.00% | 2 |
| 6 | 10 | 36 | 26 | 72.22% | 3 |
| 7 | 11 | 220 | 127 | 57.73% | 3 |
| 8 | 12 | 2,707 | 1,060 | 39.16% | 8 |
| 9 | 13 | 42,979 | 10,525 | 24.49% | 9 |
| 10 | 14 | 898,353 | 136,433 | 15.19% | 23 |
| 11 | 15 | 22,024,902 | 2,048,262 | 9.30% | 28 |
| 12 | 16 | 619,981,403 | 35,503,735 | 5.73% | 68 |
| 13 | 17 | 19,621,581,236 | 696,805,459 | 3.55% | 82 |

The exact occurrence counts of all 83 non-zero rational values across $\ell = 1,\dots,13$ are tabulated in [`certificates/table2_coefficients_1to13loops.tsv`](./certificates/table2_coefficients_1to13loops.tsv).

At thirteen loops ($n = 17$):

- All `696,805,459` non-vanishing $f$-graphs are integer multiples of $1/8$ in $[-42, 14]$.
- They span `48,973,562` distinct unlabeled planar denominators, split across 52 shards (`correlator_contributions_13_1.txt` through `correlator_contributions_13_52.txt`, see [`certificates/manifest_13loops.tsv`](./certificates/manifest_13loops.tsv)) ordered by ascending numerator multiplicity $\mu = |E^+| - 34 \in \{0,\dots,11\}$:
  - **4-wheel-free core ($I_{17}$)**: `6,541,157` active denominators (out of `11,189,799` wheel-free candidates, `600,843,575` total columns), carrying `142,541,484` non-vanishing graphs.
  - **4-wheeled sector ($R_{17}$)**: `42,432,405` active denominators obtained from twelve-loop non-vanishing graphs by 4-wheel single-source insertions, carrying `554,263,975` non-vanishing graphs.
- Independent replay of all `39,548,639,753` double-triangle markings across `17,468,942,658` marked sixteen-point target orbits yields zero residual on every formal graph-by-graph double-triangle equation $D_{17} = A_{17} c_{17} - B_{17} c_{16} = 0$.

## Boundary value at 12 loops and the 13-loop solution space

### 12-loop single-graph boundary revision

In the published twelve-loop catalogue of [arXiv:2503.15593](https://arxiv.org/abs/2503.15593), the 4-regular sixteen-point graph at 1-based index 7 (`correlator_contributions_12_1.txt`, 0-based entry 2),

```text
bced,adhf,afie,agjb,ackg,bhic,depo,bjlf,cflk,domh,einp,hmni,jonl,klmp,gpmj,gkno
```

has value $57/8$ (code `'5'`). Requiring full graph-by-graph double-triangle consistency fixes this entry to **$25/8$** (code `'1'`), independently via twelve-loop single-triangle targets and via the thirteen-loop pentagon cusp row $(z,a,b) = (0,1,4)$ on `16.7` (see [`certificates/patch_12loop_item7.json`](./certificates/patch_12loop_item7.json)). The remaining `35,503,734` non-vanishing twelve-loop entries are unchanged. In the Zenodo archive, `local_data/correlator_contributions_12_1.txt` already incorporates $25/8$.

### 13-loop homogeneous kernel and 4D Gram freedom

With $c_6,\dots,c_{16}$ fixed as above:

1. **Short-cusp homogeneous kernel**: Restricting $D_{17} = 0$ to short-cusp (3-cycle and 4-cycle) targets leaves a **16-dimensional** kernel $\ker A_{17}^{\text{short}}$, spanned by 15 sparse vectors supported on 179 graphs ([`certificates/rank17_short_kernel_15sparse.json`](./certificates/rank17_short_kernel_15sparse.json)) together with an 11-minor planar Gram determinant $K_{17}$ on a 45-edge template ([`certificates/k17_anchors_and_silent_graphs.json`](./certificates/k17_anchors_and_silent_graphs.json)).
2. **Full graph-by-graph kernel**: Imposing long-cycle seventeen-point DT rows (pentagon and hexagon cusps) contributes rank 11, eliminating $Z_{01},\dots,Z_{11}$ and leaving a **5-dimensional** formal kernel
   $$\ker A_{17}^{\text{all}} = \langle K_{17},\, e_{H_0},\, e_{H_1},\, e_{H_2},\, Z_{12} \rangle,$$
   where $H_0, H_1, H_2$ are the three planar seventeen-point graphs with zero double-triangle pairs ($34, 35, 36$ positive edges) and $Z_{12}$ is supported on 64 graphs.
3. **18-point full-DT pinning**: Requiring formal graph-by-graph liftability by one further loop ($n = 18$) imposes 66 consistency equations ([`certificates/full_dt_18pt_66rows_pinning17.json`](./certificates/full_dt_18pt_66rows_pinning17.json)) that uniquely pin the five anchor coordinates of the stored Zenodo table to
   $$\big(c_{17}(t),\, c_{17}(H_0),\, c_{17}(H_1),\, c_{17}(H_2),\, c_{17}(Z_{12,\text{lead}})\big) = \left(-\frac{1}{4},\, -\frac{15}{4},\, \frac{3}{4},\, 4,\, 2\right).$$
4. **Physical four-dimensional representatives**: In four-dimensional kinematics, $K_{17}$ vanishes identically as an $11 \times 11$ distance-matrix minor, and neither the seventeen-point pentagon row pinning `16.7` nor the 66 eighteen-point rows pinning $\ker A_{17}^{\text{all}}$ contain a spanning square-of-path $P^2$. Consequently, alternative four-dimensional representatives of the same physical correlator may differ by planar Gram null vectors. Combining the baseline table on Zenodo with the explicit basis in [`certificates/`](./certificates/) parametrizes the full formal affine solution space.

## Encoding specification

Each shard `local_data/correlator_contributions_<L>.txt` (or `correlator_contributions_<L>_<k>.txt` for $\ell = 12, 13$) stores a single Wolfram `Compress[List[String, ...]]` payload (`1:eJx...`, Base64-encoded `zlib` stream of a serialized Wolfram `List` of UTF-8 strings). Each string represents one distinct unlabeled denominator and all of its non-vanishing numerator orbits:

```text
dials|coefs|num_1;num_2;...
```

- **`dials`**: Comma-separated cyclic neighbor lists around vertices `a, b, ...` (`a..q` at $n = 17$) in a planar embedding of the positive support.
- **`coefs`**: One ASCII character per non-vanishing numerator decoration orbit. All 70 character codes of `correlator_tools.m` ($\ell \le 12$) are preserved:
  - `"a".."z","(","[","!","+","$"` $\to$ $\{1, 2, \tfrac{1}{2}, \tfrac{3}{2}, 5, \tfrac{1}{4}, \tfrac{3}{4}, \tfrac{5}{4}, \tfrac{7}{4}, \tfrac{5}{2}, \tfrac{9}{4}, 14, 4, 3, \tfrac{11}{4}, \tfrac{1}{8}, \tfrac{3}{8}, \tfrac{5}{8}, \tfrac{7}{8}, \tfrac{9}{8}, \tfrac{11}{8}, \tfrac{13}{8}, \tfrac{17}{8}, \tfrac{15}{8}, \tfrac{19}{8}, \tfrac{21}{8}, \tfrac{17}{4}, \tfrac{7}{2}, \tfrac{13}{4}, \tfrac{15}{4}, \tfrac{27}{8}\}$,
  - `"A".."Z",")","]","'","-","*"` $\to$ negatives of those 31 values,
  - `"0".."7"` $\to$ $\{0, \tfrac{25}{8}, \tfrac{23}{8}, \tfrac{33}{8}, -\tfrac{9}{2}, \tfrac{57}{8}, -10, -42\}$.
  Fourteen additional codes enter at 13 loops:

  | Code | `8` | `9` | `<` | `{` | `/` | `=` | `~` | `@` | `#` | `?` | `^` | `>` | `_` | `}` |
  | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
  | $c_{17}$ | `29/8` | `31/8` | `35/8` | `9/2` | `19/4` | `11/2` | `6` | `-23/8` | `-25/8` | `-29/8` | `-33/8` | `-35/8` | `-19/4` | `-6` |

- **`num_j`**: Semicolon-separated negative-edge multisets (`" "` when $\mu = 0$; otherwise `anchors,conn_1,conn_2,...` listing each smaller endpoint `u` in `anchors` and its sorted partners `v > u` with multiplicity in `conn_k`).

## Usage

### Wolfram Mathematica

```wolfram
Get["correlator_tools.m"];

(* Load a single 13-loop shard in bounded memory *)
s1 = correlatorGraphStrings[13, 1];
Length[s1]
graphCoefficients[s1[[1]]]
fGraphs[s1[[1]]]

(* Stream exact coefficient tallies across all shards of loop 12 or 13 *)
coefficientCounts[12]
coefficientCounts[13]
```

### Python 3 (standard library only)

```sh
# Stream and tally all non-vanishing graphs at 12 or 13 loops in O(1) memory
python3 read_correlator_data.py --loop 12
python3 read_correlator_data.py --loop 13
```

You can also import `iter_compressed_string_list` and `parse_denominator_record` from [`read_correlator_data.py`](./read_correlator_data.py) to iterate directly over `(n, denominator_edges, [(coefficient, numerator_edges), ...])` tuples without loading an entire loop order into memory.

## Repository layout

- [`correlator_tools.m`](./correlator_tools.m) — Mathematica package extended through 13 loops.
- [`read_correlator_data.py`](./read_correlator_data.py) — standalone Python 3 streaming parser and tally CLI.
- [`download_zenodo.py`](./download_zenodo.py) — downloader, `SHA-256` verifier, and `local_data/` extractor.
- [`SHA256SUMS.txt`](./SHA256SUMS.txt) — checksums for all 86 files inside `correlator_13loops_zenodo.zip`.
- [`certificates/`](./certificates/) — 1–13 loop coefficient table, 13-loop shard manifest, 12-loop boundary patch record, and 17-point kernel/boundary JSON certificates.
