# Exact hyper-Kloosterman evaluation for half-period quantum walks on norm graphs

AH (Artin–Hasse) computes hyper-Kloosterman sums exactly over binary fields, allowing both the field degree and rank to grow. These integers determine position probabilities for quantum walks on norm graphs at half their minimum operator period.

For *Exact Amplitudes on Demand for Half-Period Quantum Walks on Norm Graphs*, this repository provides the evaluator, walk and sampling programs, comparison methods, and the experimental data. The [reproduction guide](reproduce/README.md) maps each figure, table and sampling experiment to its records and commands.

## Reproduce the paper

Run from the repository root. These commands check the records for Figure 3 and Table I, the 12,288-qubit calculation and the online 64-qubit experiment with the Python standard library.

```sh
python3 -m reproduce.comparison
python3 -m reproduce.amplitude check
python3 -m reproduce.online64
```

After [building the evaluator](#build-and-run) and [installing the experiment dependencies](reproduce/README.md#software-and-measurements), run a small amplitude query, repeat the two distribution tests with fresh evaluations and regenerate Figure 4.

```sh
python3 -m reproduce.amplitude walk --small --generate
python3 -m reproduce.single.gof
python3 -m reproduce.single.summary --out fig4
```

For the complete runs see the [12,288-qubit query](reproduce/amplitude/README.md), [single-field sampling through 576 qubits](reproduce/single/README.md), [64-qubit product experiment](reproduce/online64/README.md) and [timing comparisons and integer checks](reproduce/comparison/README.md).

## Quantum task

Let $q=2^N$ and $E=\mathbb F_{q^\ell}$, with $\ell\ge2$. The norm graph joins $u,v\in E$ when $N_{E/F_q}(u+v)=1$. We consider its continuous-time Laplacian walk from any initial vertex at the half-period $t_*=\pi/2^\ell$.

Each nonzero-displacement amplitude is a normalized hyper-Kloosterman sum of rank $r=\ell-1$, evaluated at the displacement's norm. Exact evaluation therefore gives individual output probabilities. Combining these values with Deligne's bound gives a rejection sampler for the complete position distribution.

Including preprocessing, probability queries take deterministic polynomial bit time and sampling takes expected polynomial bit time, jointly in $N$ and $\ell$. The cases $N=1$ and $\ell=2$ use direct samplers. The [task description](docs/quantum_task.md) gives the formulas, expected query count and total costs.

In the comparison programs, `N` denotes the binary-field degree and `L` the arithmetic rank $L=r=\ell-1$. Each sampled position has $n=N\ell$ bits.

## Evaluator

[`ah_exact`](ah_exact/) returns $\operatorname{Kl}_r(c)$ over $\mathbb F_{2^N}$ as a signed integer. It constructs a table of shared coefficients once for each pair $(N,r)$ and then answers queries for any field polynomial and any nonzero parameter.

For $N,r\ge2$ the construction uses structured elimination, and each query applies a semilinear reduction to the specialized Frobenius matrix. The [task description](docs/quantum_task.md) states the bound $\widetilde O(N^2r^{1+\log_2 7})$ bit operations for the construction and for each query.

### Build and run

The evaluator needs a C++20 compiler, GMP with its C++ bindings and Python 3 with gmpy2.

```sh
make -C ah_exact
python3 -m ah_exact 2 2 0b111 1 2 3
```

The second command works in $\mathbb F_4=\mathbb F_2[z]/(z^2+z+1)$ at rank two and prints `3`, `-1`, `-1`. The arguments are the field degree, the rank, the field polynomial and the parameters. Bit $i$ of an integer is the coefficient of $z^i$. Without parameters the command reads one per line from standard input.

```python
from ah_exact import Solver

solve = Solver(8, 7)      # shared coefficients for N = 8, r = 7
solve(0x11b, 3)           # -21566719
```

`make -C ah_exact test` compares small cases with direct enumeration. Set `GMP=/prefix` if GMP is outside the default search path and `PYTHON=/path/to/python` to choose the interpreter. The code was built and tested on Linux x86-64 with g++ 13.3.0, GMP 6.3.0, Python 3.13.15 and gmpy2 2.3.1.

The default method `full` solves the structured system at full order. The option `--method prefix` solves a shorter system when its precision bound allows. `--check` verifies additional identities and compares each trace with the explicit ordered product of Frobenius conjugates. `--stats` writes one JSON record per stage to standard error.

`Solver` raises `OverflowError` when $Nr\ge2^{26}$ or when a packed product would exceed the limb range of GMP.

### Source

| Stage | Files |
| --- | --- |
| Shared coefficient construction | [acquire.cpp](ah_exact/src/acq/acquire.cpp), binding [structured.py](ah_exact/_native/structured.py) |
| Field validation, minimal polynomial and lift inputs | [binary.py](ah_exact/_native/binary.py) |
| Specialization, semilinear reduction and scalar norms | [exact.cpp](ah_exact/src/query/exact.cpp), [flag.hpp](ah_exact/src/query/flag.hpp), [norm.hpp](ah_exact/src/query/norm.hpp), [ring.hpp](ah_exact/src/query/ring.hpp), [poly.hpp](ah_exact/src/query/poly.hpp), binding [query.py](ah_exact/_native/query.py) |
| Integer multiplication | [fastint.hpp](ah_exact/src/query/fastint.hpp) |

Three steps are worth knowing when reading the code. Elimination runs on a rescaled system and chooses its working precision at each node of the recursion. The minimal polynomial of a parameter comes from the Berlekamp–Massey algorithm. Each scalar norm is computed as a quotient of two resultants.

## Walk in field coordinates

[Walk](ah_exact/walk.py) accepts one or more monic irreducible polynomials over the supplied base field, with coefficients in ascending order. It uses python-flint for the field operations. This example queries the amplitude from vertex 0x6130 to vertex 0x198f in a degree-five extension of GF(8).

```python
from ah_exact.walk import Walk, Tape

walk = Walk(3, 0xb, [[2, 5, 5, 4, 5, 1]])
assert walk.amplitude(0x198f, 0x6130) == (184, 32768)
tape = Tape(seed=17)
u, numerator, denominator = walk.sample(0x6130, tape=tape)
assert walk.amplitude(u, 0x6130) == (numerator, denominator)
```

The second and third return values describe the signed amplitude at the sampled vertex. For repeated samples, reuse the same tape. Omitting the tape selects system randomness. The original single-field sampling experiment uses its own field and random-draw conventions, preserved in [single](reproduce/single/README.md).

## Comparison methods

| Method | Entry point |
| --- | --- |
| PARI exact cyclic-polynomial baseline | [methods.py](core/pari_variable_rank_20260930/code/methods.py), function `run_pari` |
| Integer convolution | [convolution.py](core/rank_cost_optimized_20260930/reference/code/convolution.py) |
| Packed convolution and integer FWHT | [fast_convolution.py](core/rank_cost_optimized_20260930/code/fast_convolution.py), [fwht.py](core/rank_cost_optimized_20260930/code/fwht.py) |

These methods first tabulate all $2^N-1$ values. The PARI environment used cypari2 2.2.4, cysignals 1.12.6 and PARI 2.17.3.

[`walk_checks_20261218.zip`](walk_checks_20261218.zip) contains finite checks of the walk identities and the matrix-input sampler from 18 December 2026.

## PARI baseline

The [full-table implementation](core/pari_variable_rank_20260930/code/methods.py) has a [25-point timing table](results/pari_25_cells.csv) covering 75 runs. The [process records](reproduce/comparison/figure3_runs.csv) include the 300 signed integer outputs in the rows marked `pari_cyclic`.

`run_pari` constructs the supplied binary field and finds a primitive element. It then computes an integer cyclic-polynomial power and extracts the requested coefficients using discrete logarithms. The GP function is embedded in the cypari2 adapter, which accepts ranks `L ∈ {4,6,8,12,16}`.

The comparison used an 8 MiB initial PARI stack, a 72 GiB stack maximum and an 80 GiB address-space limit per process. Its wrapper set these values directly, bypassing `setup_pari()`. The separate `run_shared()` helper was not used in this comparison.

## License

Project code is distributed under the [MIT license](LICENSE). GMP, gmpy2, PARI, cypari2 and their dependencies are separate software with their own licenses.
