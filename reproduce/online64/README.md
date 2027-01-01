# Online RV sampling on 64 qubits

This directory reproduces “Evaluating sums on 64 qubits” in the appendix
on products of fields. The matrix input describes three fields of degrees
1, 3 and 4 over GF(256). The sampler evaluates rank-7 sums on demand and
reuses the signed value of each accepted inner proposal in its outer trial.

## Check the recorded experiment

Run from the repository root with Python 3.10 or newer. The default
command uses only the standard library and the repository's integer
[Walsh–Hadamard transform](../../core/rank_cost_optimized_20260930/code/fwht.py).

```sh
python3 -m reproduce.online64
```

The command recovers the field blocks and bit-label maps from
[input.json](input.json), recomputes all 255 nonzero entries of
[wht.json](wht.json) and uses this table to replay the eight seeds.
It checks each query and signed result, rejected and accepted proposals,
random draw counts and all final vertex labels. A mismatch raises an error.
The JSON summary reports the following counts.

| Quantity | Total | Mean per sample | Standard error | Predicted mean |
| --- | ---: | ---: | ---: | ---: |
| Outer trials | 8,773 | 8.567 | 0.255 | 9 |
| Sum evaluations | 147,019 | 143.57 | 4.62 | 146.43 |

Of 2,952 V proposals, 2,937 had all three entries nonzero. The replay
counts every inner rejection, including calls in outer trials that fail.
Standard errors use the sample standard deviation of the 1,024 individual
counts divided by 32. The predicted number of evaluations per V proposal is
`49 * (2**8-1) * (2**24-1) * (2**32-1) / 2**64`. Multiply by three for
the expected number per output.

## Repeat the online calculation

For these commands install a C++20 compiler, GMP with the C++ bindings
and Python with gmpy2 as described in the [build instructions](../../README.md).
Build once, then run the first output of batch 0.

```sh
make -C ah_exact
python3 -m reproduce.online64 --live 1
```

This returns vertex `3133524828682344292` after 24 trials and 465 calls.
To run a particular batch or the entire campaign, use

```sh
python3 -m reproduce.online64 --live 128 --batch 3
python3 -m reproduce.online64 --live 128 --all-batches
```

Each selected batch gets a fresh `ah_exact.Solver(8, 7, method="full")`.
Every inner proposal calls the solver, even for repeated parameters.
The WHT table serves only to check live results. The program compares
the first requested outputs and all intervening trials and queries with
the recorded prefix. A complete batch also verifies the full sequence of
inner displacements and random draws by digest. Both modes leave the files
unchanged. A short prefix can have a very different mean cost.

## Records and clocks

- [input.json](input.json) contains 64 row-major 8 × 8 matrices. Bit
  `i` represents the coefficient of `z**i` modulo `f = 0x11b`, and
  `delta = 2` represents `z`. The initial wire label is `start`.
  Index zero in the WHT table is an unused placeholder.
- [batches.csv](batches.csv) gives the seed, totals, historical timings,
  exit code and SHA-256 digests. Each [record](records/) is a compact
  projection of the corresponding run. `record_sha256` verifies the
  distributed gzip file. `source_sha256` identifies the original, larger
  instrumented record, which is omitted.
- Each gzip file contains JSON. Read integers at full precision.
  `queries` lists every `[parameter, signed_integer]` in order.
  `trials` lists `[method, y, R, C, I, M, draw, end]`. The recovered
  displacement `y` has 8, 24 and 32 bits from low to high. The four signed
  numerators correspond to R, V, the identity and RV with denominator
  `2**64`. The outer trial accepts when `draw < M**2`. Its queries end at
  cumulative exclusive index `end`. The accepted wire labels are `outputs`.
- [sampler.py](sampler.py) uses `random.Random(seed).getrandbits` with
  rejection. `random_draws` includes rejected draws. The original
  `[y, parameter, signed_integer, draw]` rows are recoverable from the seed.
  `units_sha256` covers the entire list of these rows and
  `decomposition_sha256` covers the recovered widths, basis and wire maps.
  Both use compact JSON without whitespace.

The recorded batches ran sequentially in separate single-threaded processes
using Python 3.13.15 and the full solver. All CSV times are nanoseconds.
The medians of the eight wall times are 37.12 ms per batch for matrix
processing and 1.23 ms per batch for preparing the sampler and solver.
Dividing each batch time by 128 before taking the median gives 74.39 ms
per output in the sampling loop and 76.11 ms for the whole process.
The latter includes startup, preparation, checks and output. The AH API
and construction times are included in their respective stages.

The live run uses the current evaluator, shares the recovered matrix
decomposition in one Python process and measures only the sampling loop.
Historical timings come from the CSV. The live timings depend on the
machine and omit the original per-call instrumentation.
