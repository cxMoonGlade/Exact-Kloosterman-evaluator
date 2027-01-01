"""Check the walk API against the adjacency spectrum on small graphs."""
import importlib.util
import math
import unittest


def hadamard(data):
    out = list(data)
    step = 1
    while step < len(out):
        for i in range(0, len(out), 2*step):
            for j in range(i, i+step):
                x, y = out[j], out[j+step]
                out[j], out[j+step] = x+y, x-y
        step *= 2
    return out


@unittest.skipUnless(importlib.util.find_spec("flint"), "walk tests require python-flint")
class WalkTests(unittest.TestCase):
    def test_half_period(self):
        from ah_exact.walk import Tape, Walk
        linear, quadratic = [0, 1], [2, 1, 1]
        for N, f, factors, delta in [
                (1, 3, [[1, 1, 1]], 1),
                (2, 7, [quadratic], 1),
                (2, 7, [[1, 1, 0, 1]], 1),
                (2, 7, [linear, linear], 2),
                (2, 7, [linear, quadratic], 1),
                (3, 11, [linear] * 3, 1),
                (3, 11, [linear] * 2, 2)]:
            with self.subTest(N=N, factors=factors, delta=delta):
                walk = Walk(N, f, factors, delta)
                field = walk.field
                adjacency = [int(field.reference(field.unpack(x)) == delta)
                             for x in range(field.Q)]
                degree = sum(adjacency)
                eigenvalues = [degree-v for v in hadamard(adjacency)]
                divisor = math.gcd(*eigenvalues)
                expected = hadamard((-1)**(v//divisor) for v in eigenvalues)
                start = field.Q-1
                for x in range(field.Q):
                    self.assertEqual(walk.amplitude(x, start), (expected[x ^ start], field.Q))
                tape = Tape(17)
                for _ in range(24):
                    u, num, den = walk.sample(start, tape=tape)
                    self.assertEqual((num, den), (expected[u ^ start], field.Q))
                    self.assertNotEqual(num, 0)


if __name__ == "__main__":
    unittest.main()
