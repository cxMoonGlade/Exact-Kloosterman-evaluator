"""Bounded correctness checks only; these are not performance measurements.

The literal reference uses carryless polynomial products followed by division,
never the baseline's field multiplication, primitive index, or convolution.
For L variables constrained to product a it enumerates the first L-1 variables
and sets the final variable to a divided by their product.  No p-adic code is
imported.  These finite checks do not certify larger untested configurations.
"""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
from pathlib import Path

import convolution


def independent_mul(a: int, b: int, f: int) -> int:
    product = 0
    for bit in range(b.bit_length()):
        if (b >> bit) & 1:
            product ^= a << bit
    degree = f.bit_length() - 1
    while product.bit_length() > degree:
        product ^= f << (product.bit_length() - f.bit_length())
    return product


def independent_pow(a: int, exponent: int, f: int) -> int:
    out = 1
    # Left-to-right evaluation, independent of the baseline's exponentiation.
    for bit in bin(exponent)[2:]:
        out = independent_mul(out, out, f)
        if bit == "1":
            out = independent_mul(out, a, f)
    return out


def literal_values(N: int, L: int, f: int, params: list[int]) -> list[int]:
    q = 1 << N
    signs = []
    for a in range(q):
        value = a
        trace = 0
        for _ in range(N):
            trace ^= value
            value = independent_mul(value, value, f)
        assert trace in (0, 1)
        signs.append(1 - 2 * trace)
    inverses = [0] + [independent_pow(a, q - 2, f) for a in range(1, q)]
    out = [0] * len(params)
    for prefix in itertools.product(range(1, q), repeat=L - 1):
        product = 1
        argument = 0
        for x in prefix:
            product = independent_mul(product, x, f)
            argument ^= x
        for i, a in enumerate(params):
            final = independent_mul(a, inverses[product], f)
            out[i] += signs[argument ^ final]
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Do not disable the assertions in correctness checks")

    unit = [1, 0, 0, 0, 0]
    a = [2, -3, 1, 0, 8]
    b = [7, 1, -2, 4, 1]
    c = [0, 3, 5, -1, 2]
    conv = convolution.cyclic_general
    assert conv(a, unit) == conv(unit, a) == a
    assert conv(conv(a, b), c) == conv(a, conv(b, c))
    signs = [1, -1, 1, 1, -1]
    assert convolution.cyclic_sign(a, signs) == conv(a, signs)
    polynomial_checks = []
    for N, f in convolution.FIELD_POLYNOMIALS.items():
        assert convolution.irreducible(N, f)
        polynomial_checks.append({"N": N, "f_hex": hex(f), "irreducible": True})
    assert not convolution.irreducible(4, 0x15)

    rows = []
    for N, f, ranks in [(2, 0x7, [1, 2, 3, 4]), (3, 0xB, [1, 2, 3]), (4, 0x13, [1, 2, 3])]:
        params = list(range(1, 1 << N))
        for L in ranks:
            expected = literal_values(N, L, f, params)
            sequential = convolution.run(N, L, f, params, method="sequential")["outputs"]
            binary = convolution.run(N, L, f, params, method="binary")["outputs"]
            assert expected == sequential == binary, (N, L, expected, sequential, binary)
            rows.append({
                "N": N, "L": L, "f_hex": hex(f), "params": params,
                "outputs": expected,
                "literal_terms": len(params) * ((1 << N) - 1) ** (L - 1),
                "literal_equals_sequential_equals_binary": True,
            })
    # Exercise instrumented accounting separately from any normal timing.
    memory = convolution.run(4, 4, 0x13, [1, 2, 3, 7], instrument=True)
    assert memory["outputs"] == convolution.run(4, 4, 0x13, [1, 2, 3, 7], method="sequential")["outputs"]
    assert not memory["timing_eligible"]
    counts = memory["instrumentation"]
    assert counts["convolution_calls"] == 3
    assert counts["integer_multiplications_derived_from_executed_dense_loops"] == 3 * 15**2
    result = {
        "status": "passed",
        "purpose": "bounded correctness, no performance timings retained",
        "convolution_sha256": hashlib.sha256(Path(convolution.__file__).read_bytes()).hexdigest(),
        "checks_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "polynomials": polynomial_checks,
        "algebra_checks": {"cyclic_identity": True, "cyclic_associativity": True, "sign_vs_general": True},
        "literal_checks": rows,
        "instrumentation_checks": True,
        "scope": "Literal all-parameter checks only for listed N,L; no claim of independent large-case truth.",
    }
    text = json.dumps(result, indent=2) + "\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(text)
    print(text, end="", flush=True)


if __name__ == "__main__":
    main()
