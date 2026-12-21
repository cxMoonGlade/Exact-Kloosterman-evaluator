"""Evaluate signed Kl_r(c) over a binary field. Build first with make -C ah_exact."""
import argparse
import json
import sys

from . import METHODS, Solver


def main():
    if hasattr(sys, "set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("N", type=int, help="field degree")
    parser.add_argument("r", type=int, help="rank")
    parser.add_argument("f", type=lambda s: int(s, 0), help="modulus, bit i encodes z**i")
    parser.add_argument("c", nargs="*", help="nonzero residues, default one per stdin line")
    parser.add_argument("--method", choices=METHODS, default="full")
    parser.add_argument("--check", action="store_true", help="verify extra algebraic identities")
    parser.add_argument("--stats", action="store_true", help="write JSON stage records to stderr")
    parser.add_argument("--hex", action="store_true", help="print signed hexadecimal integers")
    args = parser.parse_args()

    def log(row):
        print(json.dumps(row), file=sys.stderr, flush=True)

    try:
        solve = Solver(args.N, args.r, method=args.method, check=args.check,
                       stats=log if args.stats else None)
        params = (int(s, 0) for s in args.c or sys.stdin if s.strip())
        for result in solve.batch(args.f, params):
            print(hex(result) if args.hex else result, flush=True)
    except (ValueError, ArithmeticError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
