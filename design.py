"""Rigorous design certificates for the quarter-wave longitudinal chain."""

from flint import arb as A, ctx, arb_mat
from math import comb


def taps(n):
    # Return trace(L(z)^n) scaled by 2^(n/2) to give integer coefficients.
    a, b = [2], [2, 2]
    if not n:
        return a
    for _ in range(2, n + 1):
        a, b = (
            b,
            [
                2 * (x + y - z)
                for x, y, z in zip([0] + b, b + [0], [0] + a + [0], strict=True)
            ],
        )
    return b


def combin(n):
    # Count circular words with j ones and k runs of ones by their marked starts.
    return (
        [2**n]
        + [
            sum(
                (n * comb(j - 1, k - 1) * comb(n - j - 1, k - 1) * 2 ** (n - k)) // k
                for k in range(1, min(j, n - j) + 1)
            )
            for j in range(1, n)
        ]
        + [2**n]
    )


def coupling(j):
    if not j:
        return A(0), A(1)
    x = A.pi() * j / 2
    c = [1, 0, -1, 0][j % 4]
    s = [0, -1, 0, 1][j % 4]
    return -3 * (c + s * x) / (2 * x**3), 3 * (s - c * x) / x**3


def design(n, span=None):
    c = taps(n)
    assert c == c[::-1] and min(c) > 0
    J, G = zip(*(coupling(j) for j in range(n + 1)))
    u = arb_mat([[v] for v in c])

    def apply(h):
        return (
            arb_mat([[h[abs(i - j)] for j in range(n + 1)] for i in range(n + 1)]) * u
        ).entries()

    y = apply(J)
    x = apply(G)
    norm = A(sum(v * v for v in c))
    width = sum(a * b for a, b in zip(c, x)) / norm
    assert width > 0
    # Keep the exact compensator on a selected central interval.
    D = [-v / t for v, t in zip(y, c)]
    if span is not None:
        for j in range(n + 1):
            if abs(2 * j - n) > span:
                D[j] = D[n // 2]
    low = min(a.lower() for a in D)
    high = max(a.upper() for a in D)
    spread = high - low
    if span is None:
        residue = A(0)  # cancels by definition
    else:
        residue = (
            sum((w + v * z).abs_upper() ** 2 for w, v, z in zip(y, D, c)) / norm
        ).sqrt()
        assert residue.is_finite()
    return D, width, spread, residue


def certify(n, span, Dmax, wmax):
    D, g, W, r = design(n, span)
    assert W < A(Dmax)
    bound = (n + 1) * (g if span is None else 8 * (r + g))
    assert bound < A(wmax)
    return W, g, r, bound


def run():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for n, cap, g0, g1 in [
        (128, 10, "6.30e-95", "2.35e-11"),
        (256, 14, "1.82e-192", "5.91e-24"),
        (384, 17, "3.40e-290", "1.21e-36"),
    ]:
        ctx.prec = 4 * n + 192
        assert taps(n) == combin(n)
        for span, c, b in [(None, cap, g0), (3 * n // 4, 1, g1)]:
            results = certify(n, span, c, b)
            print(
                n + 1,
                span,
                "spread, Rayleigh, residual, eigenwidth upper:",
                *(v.str(10) for v in results),
            )


if __name__ == "__main__":
    run()
