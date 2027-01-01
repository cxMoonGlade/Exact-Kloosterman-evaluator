# Single-field sampling and Figure 4

Run the commands from the repository root. Build the evaluator with `make -C ah_exact`.
The tested environment used CPython 3.13.15, gmpy2 2.3.1, python-flint 0.9.0
(FLINT 3.6.0) and NumPy 2.5.3. To reproduce the random streams, use those
Python and NumPy versions. The archived timing analysis needs only Python
and NumPy. Rendering the plot also needs a TeX installation with TikZ,
the standalone class and the fonts used in [the shared plot code](../comparison/plot.py).

All experiments use starting vertex zero. The low bit of a binary polynomial
is its constant term. For the extension polynomial `h`, the list starts with
the constant coefficient and ends with the leading one. Vertex integers
pack these coordinates in successive N-bit blocks, least significant first.
Read the JSON with arbitrary-precision integer support.

## Two small graphs

```sh
python3 -B -m reproduce.single.gof
```

This regenerates the field towers, complete reference laws, 8,192 outputs
per graph and 9,999 null histograms per graph. It compares every result
in [gof.json.gz](gof.json.gz) after generation. Add
`--save new-gof.json.gz` to save fresh records in a new file.

| N | ell | f | h | sampling seed | calibration seed |
|---|---|---|---|---|---|
| 2 | 5 | 7 | [2,0,0,0,2,1] | 3307608062 | 3341162494 |
| 4 | 3 | 19 | [7,7,9,1] | 3307610060 | 3341164492 |

| N | evaluations | zero outputs | bounded draws | discarded raw values | Pearson X² | tail count | p | Holm p |
|---|---|---|---|---|---|---|---|---|
| 2 | 131250 | 920 | 270692 | 151 | 998.95824530 | 6885 | 0.6886 | 0.6886 |
| 4 | 32321 | 35 | 72834 | 11 | 4230.68246091 | 1544 | 0.1545 | 0.3090 |

The archive contains a fresh run with `ah_exact.Solver(method="full")`.
The original small-graph experiment used the earlier `ah_block_second` evaluator with precision
parameter P equal to 8 and 6 respectively. The public evaluator used P = 5
in both cases. Each proposal triggered a new call, including every rejection.
The original extra-precision checks used P + 8. Here a separate
`check=True` instance at the same precision checks the explicit ordered
product. Preflight checks and endpoint recomputations are outside the
evaluation counts in the table.

We compared the rerun against the earlier records before packaging.
The raw draws (270843 and 72845 including discards), proposed labels,
norms, signed sums, parameter degrees, decisions, output sequences,
reference weights, histograms and all 19998 calibration scores agreed
exactly. Reusing the seeds reproduces the same samples. The two runs
provide no additional independent observations.

[The sampler](sampler.py) uses `random.Random(seed).getrandbits((b-1).bit_length())`
until the value lies below b. For each output the first draw tests the
atom at zero with denominator Q², where q = 2^N and Q = q^ell. Otherwise,
one draws a position uniformly in 1 through Q−1, computes its norm by
multiplying Frobenius conjugates in FLINT and evaluates the signed sum K.
Accept precisely when a draw below r² q^(r−1) is less than K², with
r = ell−1. Repeat the position step after a rejection. A batch stops with
an error at the proposal limit of 500000 for a small graph or 8192 for a
timing batch if another proposal is needed.

[The reference calculation](gof.py) takes determinant norms and binary
traces, transforms the signs by an integer Walsh–Hadamard transform and
uses the trace Gram matrix to map vertices to Walsh indices. It also
enumerates the defining product-constrained sums and checks the signed
coefficients at all vertices. The reference probabilities are the integer
`weights` divided by Q². Null counts come from NumPy's PCG64 generator
and `multinomial`. With L the least common multiple of positive weights,
the integer score is the sum of count² × (L / weight) over positive bins.
A count at zero weight fails the check. Pearson X² equals
Q² × score / (8192 × L) − 8192. Ties enter the upper tail, giving
p = (1 + tail count) / 10000 before Holm adjustment over the two graphs.
Moving every count to the smallest label of its norm produces p = 0.0001
for both graphs. These tests measure finite-sample agreement.

In the archive, `proposals` lists [vertex, norm, signed sum, degree, accepted]
in draw order. Partition that list by the per-output lengths in `calls`.
The separate `audit` rows contain [norm, signed sum, degree]. The remaining
arrays give outputs, weights, the observed histogram and all null scores.

## Recover Figure 4 and the timing statistics

```sh
python3 -B -m reproduce.single.summary --out figure4
tectonic figure4/sampling_scaling.tex
```

The directory must be new. The command writes the 15-cell
`sampling_COSTS.csv`, `sampling_RESULTS.json` with batch means and fits,
and a self-contained TikZ source. Omit `--out` to print the summary only.
The plot uses the original axis limits. For a complete rerun outside
those limits use `--no-plot`.

[batches.jsonl.gz](batches.jsonl.gz) has one JSON object per original
process, in execution order. The first 60 processes sampled 16 labels
each. The other 60 timed 16 scalar calls each. There are four processes
per setting and mode. All completed successfully. Each object gives
the field degree N, extension degree ell, repetition `rep`, polynomial
`f`, precision `P`, seed, timings in seconds and ordered `queries` as
[parameter, signed sum, minimal-polynomial degree]. Sampling batches add
`h`, the tower seed, labels `outputs`, per-output query counts `calls`
and the two checked endpoint results `audit`. All 37225 sampling calls
had degree N. All 120 endpoint recomputations matched. The expected
sampling count is 36480 rounded to the nearest integer.

The historical measurements used one worker at a time, one thread pinned
to one CPU of an Intel Core Ultra 9 285K. The evaluator used the full
construction. These are the original clock boundaries.

- The scalar processes measured `setup_seconds` for the construction and
  its metadata checks after loading the evaluator. The 16 distinct
  parameters of each setting were reused across its four processes.
  Panel (a) uses the sum of the 16 `api_seconds` divided by 16.
  Each interval includes the solver call and its statistics callback.
  The following metadata checks have their own `check_seconds`.
- Panel (b) uses `batch_seconds` divided by 16 from the sampling
  processes. This is the loop including randomness, norms, accepted
  and rejected evaluations, checks, integer comparisons and transcript
  writing. Per-output `output_seconds` cover work up to building each
  sample record. The batch clock also includes emitting the records.
  Field setup, solver construction, post-loop determinant checks and
  first/last recomputations fall outside both panels.
- The parent measured `wall_seconds` from opening the process logs
  through child exit and closing the logs. This includes startup,
  setup, validation, the two extra calls with a second checked solver
  in sampling processes, and serialization. The separate `audit_seconds`
  include that checked solver construction, its two calls and their
  metadata checks.

Each point and bar uses the mean and sample standard deviation of four
batch means. Least squares fits log time to 1, log(N/32) and log(r/4)
over 60 batch means per panel. The slope pairs are (2.286352, 3.051623)
for evaluation and (2.256680, 5.002385) for sampling. Intervals in the
JSON use 2000 within-cell bootstrap resamples. These slopes describe
the measured grid. At N = 64 and ell = 9 the means are 69 calls per
output, 0.150654 s for setup in the scalar benchmark, 0.0453124 s per
scalar call, 3.238164 s per output in the loop and 3.449750 s per
output including startup and checks.

## Run the evaluator and sampler again

```sh
# One 160-bit batch and a separate scalar batch
python3 -B -m reproduce.single.run --mode both

# The first 16 outputs at 576 bits
python3 -B -m reproduce.single.run --N 64 --ell 9 --rep 0

# Four batches per mode at 576 bits
python3 -B -m reproduce.single.run --N 64 --ell 9 --rep 0 1 2 3 --mode both --save fresh576.jsonl.gz

# All 120 processes, then fit the fresh measurements
python3 -B -m reproduce.single.run --all --save fresh.jsonl.gz
python3 -B -m reproduce.single.summary --input fresh.jsonl.gz --no-plot --out fresh-stats
```

Choose N from 32, 48, 64, ell from 5 through 9 and repetitions from 0
through 3. The default mode is `sample`. Use `--mode scalar` for the
separate arithmetic benchmark. The original 120 processes took about
657 seconds in total on the measurement machine.

The 576-bit runs use f = 18446744073709551643, tower seed 1035626547762
and sampling seeds 3290892931 through 3290892934. The tower constructor
accepts the first irreducible monic candidate of degree nine from that
seed. Its coefficients in ascending order are

```text
[14879403798865142969, 5854426436170705428, 10565472895898863011,
 18118681066297315492, 13116703601719427371, 9368686224623500802,
 16528521243914186913, 6786194534661552299, 8762092240716076360, 1]
```

Each fresh worker takes only the mode, N, ell and repetition as arguments.
It derives the seeds and parameters and calls the public evaluator.
The parent compares the resulting queries, checked endpoints, counts
and labels with the supplied batch. A mismatch terminates the run.
The portable runner prints hex labels and optionally writes new records.
It omits machine-specific controls and per-proposal transcript I/O.
Fresh setup times cover solver construction, sampling-loop times include
in-memory recording, and wall times include child startup and JSON
transfer. Use the original records for the published clocks.

The release checks ran both modes for repetition 0 of (N, ell) = (32, 5)
and (48, 5), plus all four repetitions of (64, 9). All 64 labels and
4416 sampling evaluations at 576 bits matched the original records,
as did the 64 separate scalar results. For the complete grid we verified
the original records against their process receipts, regenerated the
sampling draws and FLINT norms, checked the decisions and output labels,
and recalculated the statistics. The packaged times come from the original
120 processes. A full fresh timing campaign is optional.
