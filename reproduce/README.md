# Reproducing the walk experiments

Run the commands below from the repository root after [building AH](../README.md#build-and-run). All input records are local. Each experiment has its own instructions and an option for a smaller run.

| Paper | What to run | What the command checks |
| --- | --- | --- |
| VII-B | [comparison](comparison/README.md) · `python3 -m reproduce.comparison.validate --ah` | Recompute 1,246 signed integers using AH and compare with the recorded references. The same module can rebuild WHT and elliptic-curve references. |
| VII-C | [comparison](comparison/README.md) · `python3 -m reproduce.comparison --out fig3` | Read 525 successful runs for Figure 3 and a separate 250 pairs for Table I. Write CSV tables and TikZ. |
| VII-D | [single](single/README.md) · `python3 -m reproduce.single.gof` | Draw 8,192 outputs on each of two graphs with the full solver, recompute independent weights and repeat 9,999 calibrations per graph. |
| VII-D | [single](single/README.md) · `python3 -m reproduce.single.summary --out fig4` | Read 120 batches, recompute both fits and write the data and TikZ for Figure 4. Choose a new output directory. |
| VII-D | [single](single/README.md) · `python3 -m reproduce.single.run --mode both` | Rerun a 160-bit sample batch and a separate batch of queries. Select `--N 64 --ell 9` for 576 bits. |
| VII-D | [amplitude](amplitude/README.md) · `python3 -m reproduce.amplitude check` | Check the 12,288-qubit record without repeating the expensive evaluation. Use `walk --generate` to recompute it. |
| Table II and Appendix D-G | [finite checks](../walk_checks_20261218.zip) · see below | Reconstruct the small walks, check the matrix input and verify the 16-qubit distributions. |
| Appendix D-G | [online64](online64/README.md) · `python3 -m reproduce.online64` | Replay all 1,024 labels using the WHT. Add `--live 128 --all-batches` to repeat all 147,019 online AH queries. |

## Software and measurements

The full checks use CPython 3.13.15, gmpy2 2.3.1, python-flint 0.9.0 (FLINT 3.6.0) and NumPy 2.5.3. The point-count comparison uses PARI/GP 2.17.3. Running the PARI table method uses cypari2 2.2.4 and cysignals 1.12.6. The plots need a TeX distribution with TikZ. After generating the two directories above, compile with `tectonic fig3/figure3.tex` and `tectonic fig4/sampling_scaling.tex`.

A typical installation with a conda-forge environment on Linux is

```sh
conda create -n walk -c conda-forge python=3.13.15 gmp=6.3.0 gmpy2=2.3.1 numpy=2.5.3 pari=2.17.3 cypari2=2.2.4 cysignals=1.12.6 pip
conda activate walk
python3 -m pip install python-flint==0.9.0
make -C ah_exact GMP="$CONDA_PREFIX" PYTHON="$(command -v python3)" test
```

Use GNU make and a C++20 compiler. For single-thread repeats, set `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1` and `MKL_NUM_THREADS=1` before starting Python. The archived timings were measured on an Intel Core Ultra 9 285K with 93.7 GiB of memory. Some table processes for Figure 3 ran concurrently. Their schedule is included with the records. Only the original timings enter the published plots. A repeat checks the integers and labels and reports its own times.

The usual build uses one compiler for both stages. For the original AH timings, the shared-coefficient library used GCC 16.2.0 and the query library used GCC 13.3.0, both with `-O3 -march=native` and GMP 6.3.0. To select compilers separately, replace the example executable names as needed and set `GMP` to your installation prefix. Running these two targets with `-B` forces a rebuild even if the libraries exist.

```sh
make -B -C ah_exact _native/libacq.so CXX=g++-16 GMP="$CONDA_PREFIX"
make -B -C ah_exact _native/exact.so CXX=g++-13 GMP="$CONDA_PREFIX"
make -C ah_exact test PYTHON="$(command -v python3)"
```

## Finite checks

Extract in a new directory. The archive includes a file manifest and detailed commands.

```sh
python3 -m zipfile -e walk_checks_20261218.zip checks-run
cd checks-run/walk_checks
sha256sum -c SHA256SUMS
python3 checks/check_walk17.py
python3 checks/walk18.py
(cd checks && python3 midscale.py verify .)
```

The 16-qubit runs use a 15-entry table. The 64-qubit runs use the online evaluator. Each directory records how to regenerate its samples with the original pseudorandom seeds. A seeded rerun tests agreement with one stream. The exact sampling claims in the paper assume independent fair bits.
