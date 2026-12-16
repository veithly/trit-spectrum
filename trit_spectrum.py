"""Exact dense convolution and correlation over any product of three-cycles.

>>> convolve([1, 2, 3], [4, 5, 6])
[31, 31, 28]
>>> correlate([1, 2, 3], [4, 5, 6])
[32, 29, 29]
"""
from operator import index


def _vector(values):
    result = [(index(x), 0) for x in values]
    n = len(result)
    if not n:
        raise ValueError("a nonempty vector is required")
    while n % 3 == 0:
        n //= 3
    if n != 1:
        raise ValueError("vector length must be a power of three")
    return result


def _butterflies(values, inverse=False):
    # An entry (a, b) represents a + b*w with w*w + w + 1 = 0.
    # w*(c,d) = (-d,c-d), w*w*(c,d) = (d-c,-c).
    step = 1
    n = len(values)
    while step < n:
        for start in range(0, n, 3 * step):
            for i in range(start, start + step):
                j, k = i + step, i + step * 2
                a, b = values[i]
                c, d = values[j]
                e, f = values[k]
                values[i] = a + c + e, b + d + f
                if inverse:
                    j, k = k, j
                values[j] = a - d + f - e, b + c - d - e
                values[k] = a + d - c - f, b - c + e - f
        step *= 3


def _combine(left, right, conjugate):
    u, v = _vector(left), _vector(right)
    n = len(u)
    if len(v) != n:
        raise ValueError("the two vectors must have equal lengths")
    _butterflies(u)
    _butterflies(v)
    for i, ((a, b), (c, d)) in enumerate(zip(u, v)):
        if conjugate:
            a, b = a - b, -b
        u[i] = a * c - b * d, a * d + b * c - b * d
    _butterflies(u, inverse=True)
    result = []
    for a, b in u:
        q, r = divmod(a, n)
        if b or r:
            raise ArithmeticError("invalid inverse spectrum")
        result.append(q)
    return result


def convolve(left, right):
    """Return sum_{x+y=z} left[x] * right[y] at index z, without trit carries."""
    return _combine(left, right, False)


def correlate(left, right):
    """Return sum_{y-x=z} left[x] * right[y] at index z, without trit borrows."""
    return _combine(left, right, True)
