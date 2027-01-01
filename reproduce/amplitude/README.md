# One transition amplitude on 12,288 qubits

This is the single query in Section VII-D. The [record](large.json) supplies the base polynomial `K.f`, extension polynomial `E.g`, vertices `query.v` and `query.u`, norm, signed integer `result.Kl`, checks and stage timers. Integers are hexadecimal. Bit i gives the coefficient of z^i in the base field. Each consecutive N-bit block of a vertex gives one coefficient over that field, starting with the constant coefficient. The list for g also starts at the constant coefficient.

The timed case has N = 1024, extension degree 12 and rank 11. Its amplitude is the signed integer `-Kl` divided by 2^11264. The program prints the equivalent fraction with denominator 2^12288. A [15-qubit example](small.json) follows the same selection rule and is small enough to check by enumeration.

## Run from the repository root

The lightweight check uses Python's standard library. It verifies the seeds, the selected candidate at the recorded attempt, the binary irreducibility certificate, the parameter degree and trace, and the archived sum's sign, length, bound and low bits. It also checks reported times against the records.

```sh
python3 -m reproduce.amplitude check
```

Install python-flint and build the [evaluator](../../README.md#build-and-run) to run the following examples. The first computes the small amplitude, checks the norm against a multiplication determinant and checks the sum by direct enumeration. Expect 184/32768. The second regenerates the large field inputs and computes the norm in two ways. It uses the saved sum for the congruence test.

```sh
python3 -m reproduce.amplitude walk --small --generate
python3 -m reproduce.amplitude inputs --generate
```

The optional `--generate` repeats the search for the least binary modulus and for the first irreducible polynomial in the seeded stream. The recorded extension polynomial was the ninth candidate. Without this option the programs start from the recorded field description.

## Repeat the expensive evaluation

Choose **one** command for a full computation. Both build the shared coefficients from scratch. The first begins with the recorded parameter. The second repeats the field construction and queries the walk from the two vertices. Each checks every bit of the evaluated integer against the archive.

```sh
python3 -m reproduce.amplitude sum
python3 -m reproduce.amplitude walk --generate
```

The original single-thread run on CPU 0 took 1,736.27 s including input generation and checks, with 3,739,700 KiB peak resident memory. Construction took 1,325.27 s and the amplitude call took 332.18 s. The process timer covers the field search, which is outside both intervals. For a fresh Linux process measurement, prefix the second command with `/usr/bin/time -v taskset -c 0` or choose another allowed CPU.

The [historical log](large.log) retains the original timing and check lines, with the output path shortened. The JSON records retain the original native binary digests. The log's two Python walk modules are combined in [walk.py](../../ah_exact/walk.py) for this release. The Python source hashes in the log describe the original files. New timings may differ. Repeating this computation checks agreement with the recorded integer. The independent determinant checks the norm, and the congruence checks the lowest 12 bits of the sum. Neither is an independent evaluation of the full 5,120-bit integer.
