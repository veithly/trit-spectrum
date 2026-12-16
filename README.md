# trit-spectrum

Exact integer convolution and cross-correlation of vectors indexed by ternary strings.
Python 3.10+, no dependencies. Copy `trit_spectrum.py` into your project.

```python
>>> from trit_spectrum import convolve, correlate
>>> first = [0, 1, 0] + [0] * 6
>>> second = [0, 0, 1] + [0] * 6
>>> convolve(first, second)
[1, 0, 0, 0, 0, 0, 0, 0, 0]
>>> correlate(first, second)
[0, 1, 0, 0, 0, 0, 0, 0, 0]

```

The two inputs are equal-length iterables of integers. Their length must be a power of 3, including 1. Each index is interpreted in base 3. Addition and subtraction are digitwise modulo 3: **no carries**. This is not ordinary cyclic convolution of length 9, 27, etc.

- `convolve(a, b)[z]` adds `a[x] * b[y]` for all x + y = z.
- `correlate(a, b)[z]` adds the same products for all y − x = z.

For example, a weighted histogram over three-state sensors can be compared against a second histogram under every vector of state shifts. The result at index 0 gives their dot product.

The transform uses pairs of arbitrary-precision integers to represent elements of the Eisenstein ring. Each butterfly multiplies by an exact cube root of unity using only addition and subtraction. The final inverse checks that every output is an ordinary integer. Complexity for length N is O(N log N) arithmetic operations and O(N) entries of working memory; large integers incur their usual bit costs.

Run `python -m unittest` and `python -m doctest README.md trit_spectrum.py`. The tests include 600 comparisons to direct nested loops, reversed shifts, invalid lengths and coefficients longer than 8,000 bits.
