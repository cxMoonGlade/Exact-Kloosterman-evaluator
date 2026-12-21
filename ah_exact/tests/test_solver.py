"""Small independent sums, both methods, and the streaming public API."""
import json
import subprocess
import sys
import unittest

from ah_exact import METHODS, Solver


def enumerate_sums(f, rank):
    """Convolve by the additive character on the multiplicative group."""
    q = 1 << (f.bit_length() - 1)

    def multiply(x, y):
        z = 0
        while y:
            if y & 1:
                z ^= x
            y >>= 1
            x <<= 1
            if x & q:
                x ^= f
        return z

    def character(x):
        trace = 0
        for _ in range(f.bit_length() - 1):
            trace ^= x
            x = multiply(x, x)
        return (-1) ** trace

    signs = [character(i) for i in range(q)]
    result = [0] * q
    result[1] = 1
    for _ in range(rank):
        sums = [0] * q
        for a in range(1, q):
            for b in range(1, q):
                sums[multiply(a, b)] += result[a] * signs[b]
        result = sums
    return result[1:]


class SolverTests(unittest.TestCase):
    def test_exact(self):
        for method in METHODS:
            for rank in (1, 2, 3, 6):
                solve = Solver(4, rank, method=method, check=True)
                for f in (0b10011, 0b11001):
                    with self.subTest(method=method, rank=rank, f=f):
                        self.assertEqual(list(solve.batch(f, range(1, 16))),
                                         enumerate_sums(f, rank))
                for f in (2, 3):
                    self.assertEqual(Solver(1, rank, method=method)(f, 1), (-1) ** rank)

    def test_larger_field(self):
        f = 0b1000011  # z^6 + z + 1
        for method in METHODS:
            for rank in (2, 5):
                with self.subTest(method=method, rank=rank):
                    self.assertEqual(list(Solver(6, rank, method=method).batch(f, range(1, 64))),
                                     enumerate_sums(f, rank))

    def test_default_is_full(self):
        events = []
        Solver(4, 3, stats=events.append)
        self.assertEqual(events[0]["method"], "full")
        self.assertTrue(events[0]["full_order"])

    def test_streaming(self):
        events = []
        solve = Solver(4, 3, stats=events.append)
        stream = solve.batch(19, iter([1, 2, 0]))
        self.assertEqual(len(events), 1)
        next(stream)
        self.assertEqual(events[-1]["rho"], 1)
        next(stream)
        self.assertEqual(events[-1]["rho"], 4)
        with self.assertRaises(ValueError):
            next(stream)
        self.assertEqual([e["stage"] for e in events], ["construction", "query", "query"])

    def test_reject_invalid(self):
        for args in ((True, 2), (0, 3), (3, -1)):
            with self.assertRaises(ValueError):
                Solver(*args)
        with self.assertRaises(ValueError):
            Solver(2, 2, method="unknown")
        with self.assertRaises(OverflowError):
            Solver(2, 200_000)
        for method in METHODS:
            with self.assertRaises(OverflowError):
                Solver(1 << 25, 2, method=method)
            solve = Solver(2, 2, method=method)
            for args in ((5, 1), (6, 1), (7, 0), (7, 4), (11, 1), (-7, 1), (7, True)):
                with self.assertRaises(ValueError):
                    solve(*args)

    def test_cli(self):
        cmd = [sys.executable, "-B", "-m", "ah_exact", "2", "2", "0b111",
               "--stats", "--check", "--hex"]
        proc = subprocess.run(cmd, input="1\n0x2\n3\n", text=True, capture_output=True, check=True)
        self.assertEqual(proc.stdout.splitlines(), ["0x3", "-0x1", "-0x1"])
        setup, *queries = map(json.loads, proc.stderr.splitlines())
        self.assertTrue(setup["full_order"])
        self.assertEqual([row["rho"] for row in queries], [1, 2, 2])


if __name__ == "__main__":
    unittest.main()
