# block-partition-cover

Choose shared cut points across aligned 0/1 rows so that the number of distinct
building blocks needed to make them is as small as possible.

A longer illustrated explainer is in [docs/index.html](docs/index.html) (in Japanese).

## The problem

Each row is a target you may want to build, for example one variant in a
combinatorial mutant library, written as a 0/1 string over the same positions.
All rows are cut at the same points into segments of allowed widths (say 2, 3
or 4). A *block* is a (segment position, bit pattern) pair: rows with the same
bits in the same segment share it, while the same bits at another position count
as a different block.

The task is to minimise the number of distinct blocks, subject to:

- **must-build rows** that have to be included, and
- a **minimum number of rows** to build (`--cover`). Other rows may be dropped.

## Why rank / SVD does not apply

The objective counts distinct patterns, not linear dimensions. The set
`{00, 01, 11}` has 3 distinct values, so it needs 3 blocks, but its GF(2) rank
is only 2 (`00` is the zero vector, and `01` and `11` span the rest).
A low-rank factorisation therefore says nothing about how many blocks to make.

## Modes

| `--mode` | What it does | Guarantee |
|---|---|---|
| `ilp` (default) | For every partition, chooses which rows to build. Uses PuLP if it can be imported, otherwise a built-in exhaustive search over drop sets with an early stop at a lower bound. | Exact; exponential time |
| `dp` | Shortest path over cut positions, with **every row built** (`--cover` and `--must` are ignored). | Exact for that case; polynomial |
| `brute` | Every partition times every drop set. A cross-check. | Exact; small inputs only |

`--mode all` runs the three. Several solutions can tie; only one is reported.

## Install

Python 3 (tested with 3.9), no required packages. Clone the repository and run it.

PuLP is optional. If it is importable it is used automatically; if the solver
then fails — in the one environment tried (Apple Silicon), the CBC binary
bundled with PuLP failed with `Bad CPU type in executable` — the run falls back
to the built-in search and says so on stderr. The PuLP path itself is unverified.

`dp_min.py` is a standalone, dependency-free version of the `dp` mode that reads
one 0/1 string per line: `python3 dp_min.py rows.txt --widths 2,3,4`.

## Input

```json
{"labels": ["p1", "p2", "p3"], "rows": ["010", "110"]}
```

`labels` (column names) is optional. All rows must have the same length.

## Example

[data/example.json](data/example.json) is synthetic: 10 rows over 8 positions.
Building all of them takes 12 blocks:

```
$ python3 block_cover.py data/example.json
rows M=10, columns N=8, widths=[2, 3, 4], cover=10, must=[]
columns: ['p1', 'p2', 'p3', 'p4', 'p5', 'p6', 'p7', 'p8']

=== ilp (rows may be dropped, exact) ===
minimum blocks = 12
partition = 2+2+2+2   keep 10/10  (bnb)
  seg1 ['p1', 'p2']: 01, 10, 11   [3]
  seg2 ['p3', 'p4']: 00, 01, 10   [3]
  seg3 ['p5', 'p6']: 00, 01, 10   [3]
  seg4 ['p7', 'p8']: 00, 01, 10   [3]
  total = 12
```

If only 7 rows are needed, but rows 0 and 1 (indices are 0-based) are mandatory,
9 blocks are enough:

```
$ python3 block_cover.py data/example.json --cover 7 --must 0,1
rows M=10, columns N=8, widths=[2, 3, 4], cover=7, must=[0, 1]
columns: ['p1', 'p2', 'p3', 'p4', 'p5', 'p6', 'p7', 'p8']

=== ilp (rows may be dropped, exact) ===
minimum blocks = 9
partition = 4+4   keep 7/10  (bnb)
  seg1 ['p1', 'p2', 'p3', 'p4']: 0100, 0101, 0110, 1010, 1100   [5]
  seg2 ['p5', 'p6', 'p7', 'p8']: 0010, 0100, 0101, 1000   [4]
  total = 9
dropped rows: [4, 5, 6]
```

## JSON output

`--json` prints only JSON to stdout:

```
$ python3 block_cover.py data/example.json --cover 7 --must 0,1 --json
{"mode": "ilp", "blocks": 9, "comp": [4, 4], "keep": [0, 1, 2, 3, 7, 8, 9], "drop": [4, 5, 6], "segments": [{"columns": [0, 1, 2, 3], "labels": ["p1", "p2", "p3", "p4"], "patterns": ["0100", "0101", "0110", "1010", "1100"]}, {"columns": [4, 5, 6, 7], "labels": ["p5", "p6", "p7", "p8"], "patterns": ["0010", "0100", "0101", "1000"]}]}
```

`comp` is the list of segment widths; `keep` and `drop` are row indices;
`columns` are 0-based. `blocks` is `null` if there is no solution. With
`--mode all` the output is a list of three such objects.

## Tests

```
python3 test_block_cover.py
```

It exits non-zero on the first failed check.

## Performance

- `dp` is effectively instant: about 1 ms for 30 rows x 80 columns.
- `ilp` grows exponentially with the number of columns, because it visits every
  partition. With the built-in search, 12 random rows, `--cover 6`, two must
  rows and widths 2,3,4 took 0.3 s at 20 columns, 1.44 s at 24 and 7.35 s at 28
  on an Apple Silicon Mac. Treat about 30 columns as the practical ceiling.
- The built-in search also grows combinatorially with the number of droppable
  rows.

## Relation to prior work

Optimising fragment partitioning and reuse is not new:

- Blakes et al. (2014), *ACS Synthetic Biology*, maximise DNA reuse in library
  assembly. [doi:10.1021/sb400161v](https://doi.org/10.1021/sb400161v)
- Hoch et al. (2023), GGAssembler, *bioRxiv*, partition fragments by shortest
  path from per-position diversity.
  [doi:10.1101/2023.05.18.541394](https://doi.org/10.1101/2023.05.18.541394)

What appears to be different here, as far as a literature search in December 2026
went (this is not a proof of novelty), is starting from an explicitly enumerated
set of correlated target rows and choosing *which* rows to build and the shared
cut points at the same time, with must-build rows and a minimum coverage count.

## Limitations

- The exact computational complexity of the row-selection variant is unsettled.
  With the cut points fixed, it is a special case of minimum k-union.
- The objective counts distinct block types only. It ignores fragment length,
  vendor pricing and assembly chemistry.

## License

MIT. See [LICENSE](LICENSE).
