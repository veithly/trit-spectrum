import random
import unittest
from trit_spectrum import convolve, correlate


def manual(left, right, sign=1):
    row = [0] * len(left)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            x, y, place, k = i, j, 1, 0
            while x or y:
                k += ((sign * (x % 3) + y % 3) % 3) * place
                x, y, place = x // 3, y // 3, place * 3
            row[k] += a * b
    return row


class TestSpectrum(unittest.TestCase):
    def test_order(self):
        # Index 1 plus index 2 is zero, not 3.
        a = [0, 1, 0] + [0] * 6
        b = [0, 0, 1] + [0] * 6
        self.assertEqual(convolve(a, b), [1] + [0] * 8)
        self.assertEqual(correlate(a, b), a)
        self.assertEqual(correlate(b, a), b)

    def test_random(self):
        rng = random.Random(8675309)
        for k in range(5):
            for _ in range(60):
                a, b = [[rng.randrange(-20, 21) for _ in range(3**k)] for _ in range(2)]
                self.assertEqual(convolve(a, b), manual(a, b))
                self.assertEqual(correlate(a, b), manual(a, b, -1))

    def test_big(self):
        a = [1 << 3000, -(1 << 50), (1 << 9000) - 1] * 3
        b = [i**9 - 200 for i in range(9)]
        self.assertEqual(convolve(a, b), manual(a, b))
        self.assertEqual(correlate(a, b), manual(a, b, -1))

    def test_input(self):
        a = [3, 0, -1]
        self.assertEqual(convolve(iter(a), iter(a)), manual(a, a))
        self.assertEqual(a, [3, 0, -1])
        for x, y in (([], []), ([1, 2], [3, 4]), ([1], [2, 3, 4])):
            with self.assertRaises(ValueError):
                correlate(x, y)
        with self.assertRaises(TypeError):
            convolve([0.5], [3])

    def test_norm(self):
        a = [i % 13 - 5 for i in range(3**8)]
        b = correlate(a, a)
        self.assertEqual(b[0], sum(x*x for x in a))
        self.assertEqual(sum(b), sum(a)**2)
        self.assertEqual(convolve(a, [1] * len(a)), [sum(a)] * len(a))


if __name__ == "__main__":
    unittest.main()
