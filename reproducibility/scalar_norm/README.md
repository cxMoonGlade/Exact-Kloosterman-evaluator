# Exact scalar-norm diagnostic

Run `python scalar_norm_diagnostic.py` with Python 3.11 or later. No third-party packages are required. The JSON protocol fixes the input grid, comparison rules and resource limit; the script writes `scalar_norm_diagnostic.json`.

The retained run passed 263 cases and 1,207 recursive nodes. Independent integer Bareiss determinants agreed with Frobenius products, and dense modular arithmetic checked the stated displacement, Schur-complement and inverse identities.

This is a finite diagnostic of the scalar-norm identities. It does not validate the complete accelerated AH route, its asymptotic complexity or semilinear triangularization, and it is not a performance benchmark.
