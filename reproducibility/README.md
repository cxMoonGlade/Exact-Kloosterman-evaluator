# Half-period quantum-walk reproduction materials

These materials reproduce the recorded arithmetic-query and complete-position sampling experiments and provide additional exact diagnostics.

## Sampling experiment

Download `quantum_sampling_source.zip`, unzip it, and follow the enclosed `quantum_sampling/README.md`. It includes the original 122 run records, analysis and plotting scripts, portable sampling workers, original native C kernels, required FLINT headers and license files, and source-correspondence checks. Compiled binaries are excluded and built locally.

The original records support 60 arithmetic-query runs, 60 complete-position sampling runs and two small-graph distribution tests. The package also preserves the N=24 reference comparisons (20 distinct parameter/rank pairs). No performance timings were replaced during preparation of this package.

The standard-library record replay supports Python 3.11 or later. The pinned NumPy reanalysis and worker environment requires Python 3.12 or later; the validated environment uses Python 3.13.15, python-flint 0.9.0 and FLINT 3.6.0 on Linux x86-64 LP64. The enclosed README gives full prerequisites and commands.

Checks completed on a fresh extraction: manifest and source-correspondence verification; native build; two small-graph exact laws and sample-prefix replay; all recorded rejection decisions; fit/bootstrap replay; and both 9,999-replicate distribution calibrations. Portable launchers adjust environment paths and historical diagnostic checks; newly measured timings must be reported separately from the original results.

## Additional diagnostics

- `scalar_norm/` checks small unramified-ring scalar norms and structured-matrix identities with exact arithmetic.
- `subfield_validation.zip` contains independent small-field Walsh-sum/Newton predictions and 45 AH comparisons at N=32,48,64, r=4,...,8 with parameters of degree one or two. These cases validate the proper-subfield path, including matrix traces and recurrence predictions; they do not cover arbitrary degree-N parameters.

Each diagnostic includes its protocol, script, retained results and scope. `SHA256SUMS` identifies every distributed file. Historical machine paths in provenance records are retained as metadata and are not runtime dependencies. Third-party licenses are included; no new license is assigned to the original author code by this packaging step.
