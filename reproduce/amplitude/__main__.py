"""Replay the half-period amplitude experiment of Section VII-D."""
import argparse
import json
import random
from pathlib import Path
from time import perf_counter

from .field import degree_over_f2, enumerate_sum, rabin, smallest_f, trace_bit


def check(ok, item):
    if not ok:
        raise ValueError(f"Mismatch in {item}")


def generate(data):
    """Repeat the original search, including candidates rejected by FLINT."""
    import flint

    N, ell = data["N"], data["ell"]
    K, E = data["K"], data["E"]
    f, screened, tested = smallest_f(N, flint)
    check((f, screened, tested) == (int(K["f"], 16), K["candidates_screened"],
                                    K["candidates_given_to_flint"]), "base field search")
    modulus = flint.fmpz_mod_poly_ctx(2)([(f >> i) & 1 for i in range(N+1)])
    F = flint.fq_default_ctx(modulus=modulus)
    P = flint.fq_default_poly_ctx(F)
    rng = random.Random(E["seed"])
    for step in range(1, E["attempts"]+1):
        g = [rng.getrandbits(N) for _ in range(ell)] + [1]
        if g[0] and P([flint.fq_default([(v >> i) & 1 for i in range(N)], F)
                       for v in g]).is_irreducible():
            check(step == E["attempts"] and [hex(v) for v in g] == E["g"],
                  "first irreducible extension polynomial")
            return
    raise ValueError("No irreducible extension polynomial at the recorded attempt")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["check", "inputs", "sum", "walk"],
                        help="check a record, include norm checks, recompute a sum or rerun a walk")
    parser.add_argument("--small", action="store_true", help="use the 15-qubit example")
    parser.add_argument("--generate", action="store_true", help="repeat the field searches")
    args = parser.parse_args()
    path = Path(__file__).with_name("small.json" if args.small else "large.json")
    data = json.loads(path.read_text())
    N, ell = data["N"], data["ell"]
    r, n, q = ell-1, N*ell, 1 << N
    K, E, Q, result = (data[k] for k in ("K", "E", "query", "result"))
    f = int(K["f"], 16)
    g = [int(x, 16) for x in E["g"]]
    u, v = int(Q["u"], 16), int(Q["v"], 16)
    c, value = int(result["parameter"], 16), int(result["Kl"], 16)
    check(data["status"] == "completed" and all(data["checks"].values()), "status")
    check((r, n) == (data["rank"], data["qubits"]), "dimensions")
    check((N, ell) == ((3, 5) if args.small else (1024, 12)), "case")
    check(q < f < 2*q and 0 < c < q and c == int(result["norm"], 16), "field data")
    check(f == q + sum(1 << i for i in K["low_terms"]), "base polynomial")
    check(K["rabin"] == rabin(f, N) and K["rabin"]["irreducible"], "Rabin certificate")
    check(E["seed"] == 0xC8261226 + 1000*N + ell, "tower seed")
    check(Q["seed"] == 0xC9261226 + 1000*N + ell, "query seed")
    rng = random.Random(E["seed"])
    for _ in range(E["attempts"]):
        candidate = [rng.getrandbits(N) for _ in range(ell)] + [1]
    check(candidate == g, "recorded extension polynomial")
    rng = random.Random(Q["seed"])
    check(v != u and (v, u) == (rng.getrandbits(n), rng.getrandbits(n)), "vertices")
    if args.generate:
        generate(data)
        print("Both searches agree with the recorded inputs.", flush=True)

    started = perf_counter()
    if args.mode == "sum":
        from ah_exact import Solver
        computed = Solver(N, r, method="full")(f, c)
        check(computed == value, "full signed sum")
    if args.mode in ("walk", "inputs"):
        from ah_exact.walk import Fields, Walk, binary_product
        if args.mode == "walk":
            entries = []
            walk = Walk(N, f, [g], trace=entries)
            numerator, denominator = walk.amplitude(u, v)
            field = walk.field
            check(walk.count == {"norm": 1, "query": 1}, "number of calls")
            check(entries == [["unit", u ^ v, c, c, value, numerator]], "query and result")
            check((numerator, denominator) == ((-1)**r * q * value, 1 << n), "amplitude")
            print("New walk timers in seconds:", {k: t/1e9 for k, t in walk.time.items()})
        else:
            field = Fields(N, f, [g], 1)
            check(field.norm(field.unpack(u ^ v)) == c, "resultant norm")
        check(field.reference(field.unpack(u ^ v)) == c, "determinant norm")
        if args.small:
            check(enumerate_sum(r, c, f, N, binary_product) == value, "enumerated sum")

    tr = trace_bit(c, f, N)
    check(result["parameter_trace"] == tr, "field trace")
    check(result["parameter_degree_over_F2"] == degree_over_f2(c, f, N), "degree")
    check(value.bit_length() == result["Kl_bits"] and
          ((value > 0) - (value < 0)) == result["Kl_sign"], "sign and length")
    check(value*value <= r*r*q**(r-1), "Deligne bound")
    d = (q**r - 1) // (q - 1)
    check(((-1)**(r-1)*value - d + (tr << r)) % (1 << (r+1)) == 0, "low bits")
    if not args.small:
        log = path.with_suffix(".log").read_text()
        check("wall 1736.27 s" in log and "max RSS 3739700 kB" in log and "exit=0" in log,
              "process record")
        check(round(data["seconds"]["engine"]["acquire"], 1) == 1325.3 and
              round(data["seconds"]["amplitude_wall"], 1) == 332.2, "reported times")
    print(f"{n} qubits, {args.mode} passed in {perf_counter()-started:.3f}s after input checks.")
    if args.mode in ("sum", "walk"):
        print(f"Full signed sum agrees. Amplitude = {hex((-1)**r*q*value)} / 2^{n}")
    else:
        print("Used the archived integer for the bound and congruence checks.")


if __name__ == "__main__":
    main()
