# Integer checks and four-query timings

Run these commands from the repository root. The archive check needs only Python 3.10+ and this checkout. See the [environment and build instructions](../README.md#software-and-measurements) for the optional recomputations.

```sh
python3 -B -m reproduce.comparison --out fig3
tectonic fig3/figure3.tex
```

The first command checks the recorded integers, recovers the inputs and pair order, prints Table I, and writes `figure3.csv`, `table1.csv` and a standalone TikZ file. Omit `--out fig3` for a read-only check. The second command draws Figure 3. With a populated Tectonic cache, use `tectonic --only-cached fig3/figure3.tex`.

## Section VII-B

[validation.csv](validation.csv) contains all 1,246 distinct triples `N,r,c`, the field polynomial `f`, the degree `rho` of the Frobenius orbit of `c`, the reference method and the two signed integers. Bit *j* is the coefficient of degree *j* in the polynomial basis. The monic bit is present in `f`. Read all integer columns as arbitrary-precision decimal integers. The field representation at N = 48 differs between Sections VII-B and VII-C.

| Method | Inputs and source of reference values | What the archive check does |
| --- | --- | --- |
| `wht` | Integer Walsh–Hadamard tables. All nonzero parameters at N = 8 and ranks 5–7, then 16 parameters each at N = 12, 16, 20, 22 and ranks 4–8. | Regenerates parameter sets and checks all 1,085 stored comparisons. |
| `wht24` | The 20 values from the full-table WHT runs in Figure 3. | Also checks the inputs and values against all three measured repetitions. |
| `elliptic` | PARI/GP 2.17.3 counted points on y² + xy = x³ + c², including the point at infinity. | Recomputes the 96 references from the 48 recorded cardinalities using K₂ = #C − 2ᴺ − 1 and K₃ = K₂² − 2ᴺ. |
| `Newton` | All three nonzero elements of the order-four subfield at N = 32, 48, 64 and ranks 4–8. | Rebuilds the small WHT tables at degrees kρ for k = 1,…,r. Newton's identities extend the traces (−1)ʳ⁻¹ Kᵣ to power N/ρ for all 45 comparisons. |

The 16-parameter WHT groups begin with 1, 2, 3 and 2ᴺ−1. The point-count groups begin with 1 and 2. [validate.py](validate.py) uses the original Python seeds and skips duplicates. The default check compares archived evaluator outputs to their references. To rerun the full-order evaluator or regenerate the larger references, choose one or more of the following commands.

```sh
python3 -B -m reproduce.comparison.validate --item 8 5 1
python3 -B -m reproduce.comparison.validate --ah
python3 -B -m reproduce.comparison.validate --gp gp
python3 -B -m reproduce.comparison.validate --wht-through 16
```

The first command should give −80895. The second checks all 1,246 cases with the current `ah_exact.Solver`. The third runs the GP executable on all 48 curves. The last command rebuilds the WHT tables through N = 16. Use 20, 22 or 24 for the larger tables. Memory grows exponentially. Individual N = 24 table builds used several GiB and took minutes on the original machine.

## Section VII-C

[cases.csv](cases.csv) maps each `N,r` to one field polynomial, four ordered parameters and their four expected answers. The recorded `k0` through `k3` follow the same order. [cases.py](cases.py) regenerates the parameters, checks their degrees (1, N, N, N) and reconstructs the Table I schedule. Figure 3 used earlier evaluator outputs as comparison values. The five table methods independently compute the same integers through N = 16, with WHT extending to N = 24. The larger Figure 3 points check agreement between evaluator versions. For Table I the reference computation used cyclic integer polynomial powers in FLINT. At N = 12 and 16 the two campaigns share inputs and answers. Rebuild all 100 Table I reference integers with python-flint using

```sh
python3 -B -m reproduce.comparison.validate --flint
```

- [figure3_runs.csv](figure3_runs.csv) has 525 successful runs. Each of the 175 plotted points uses the median of three `wall_s` values and whiskers at their minimum and maximum. All 135 evaluator processes ran serially on CPU 0. The table programs had 120 serial runs on CPU 4, including all 15 WHT runs at N = 24. The remaining 270 ran in a separate phase with at most five jobs on distinct cores. One extra row records the interrupted N = 16, r = 6 binary convolution, repetition 0, exit −9. Its four outputs are empty. Only the completed retry `a01` contributes to the figure. The check also matches all 75 PARI timings and schedules to the [earlier release](../../results/pari_25_cells.csv).
- [table1_runs.csv](table1_runs.csv) has 500 successful processes in launch order on CPU 4. Consecutive rows form a pair identified by `N,r,rep`. Each method went first in five of the ten pairs. Divide the median WHT `wall_ns` by the median evaluator `wall_ns` for each setting. In rank order 4, 6, 8, 12, 16 the smallest degrees favoring the evaluator are 13, 13, 13, 13, 14.

The parent measured from process launch through exit, including imports, setup, computation and output. The evaluator constructed coefficients once and answered four queries. Each table method built all 2ᴺ−1 entries. `start_ns` and `stop_ns` are relative to the first launch **within each batch**. They delimit the measured interval for the evaluator and the paired runs. For concurrent table jobs they bound the supervisor call and allow overlap checks. Serial table jobs in Figure 3 have only elapsed time. The figure combines sessions. Table I comes from a separate paired session.

## New measurements

Build AH first. The first command starts six fresh processes for one small setting. The second checks all six programs once and requires cypari2 for PARI. The third repeats one Table I setting in ten pairs.

```sh
python3 -B -m reproduce.comparison.benchmark 4 4 --method ah fwht --repeats 3
python3 -B -m reproduce.comparison.benchmark 4 4 --method ah fwht pari_cyclic conv_sequential conv_binary kronecker_binary
python3 -B -m reproduce.comparison.benchmark --paired 12 4
```

Use `--paired` without a setting for all 250 pairs. Use `--grid` for all 525 figure runs, or restrict the grid with `--method`. A complete grid can take many hours. The PARI worker uses the original 8 MiB initial stack with a 72 GiB virtual address reservation. Optional `--cpu ID` binds each child to an available Linux CPU.

The portable runner launches processes serially and sets the thread-count environment variables to one. It supplies the four inputs on the command line, includes startup through exit in each timing and checks answers in the parent. JSON lines on standard output contain the new records. Summaries go to standard error. The original workers also read input files, collected diagnostics and checked loaded files under a supervisor with resource limits. The portable runner omits that instrumentation and the original concurrent schedule. The resulting wall times can differ appreciably, especially for small fields. They never enter the archived figure or table.
