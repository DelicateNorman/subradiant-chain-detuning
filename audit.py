"""Independent integer polynomial, moment-integral and physical-basis checks."""

from math import lcm
from mpmath import mp
from flint import ctx
from design import design, certify, taps


def check(n):
    mp.dps = n + 105
    ctx.prec = 4 * n + 256
    # Physical basis, no alternating gauge in interaction terms.
    c = [(-1) ** j * u for j, u in enumerate(taps(n))]
    norm = sum(x * x for x in c)
    # Autocorrelations: integrate the cosine terms before summing.
    q = lcm(*range(1, n + 1))
    a = b = 0
    for j in range(1, n + 1):
        corr = sum(v * w for v, w in zip(c, c[j:]))
        a += corr * [0, 1, 0, -1][j % 4] * (q // j) ** 3
        b += corr * [1, 0, -1, 0][j % 4] * (q // j) ** 2
    t = mp.pi * q / 2
    width = 1 + 6 * (a / t**3 - b / t**2) / norm
    assert width > 0
    scale = mp.pi / 2
    J = [mp.mpf(0)] + [
        -mp.mpf("1.5")
        * mp.re((1 - 1j * j * scale) * mp.exp(1j * j * scale))
        / (j * scale) ** 3
        for j in range(1, n + 1)
    ]
    out = [mp.fsum(J[abs(i - j)] * v for j, v in enumerate(c)) for i in range(n + 1)]
    deltas = [-w / v for w, v in zip(out, c)]
    spread = max(deltas) - min(deltas)
    edge = [i for i in range(n + 1) if abs(2 * i - n) > 3 * n // 4]
    res = mp.sqrt(mp.fsum((out[i] + c[i] * deltas[n // 2]) ** 2 for i in edge) / norm)
    full = design(n)
    partial = design(n, 3 * n // 4)

    def compare(v, ball):
        assert abs(v / mp.mpf(ball.mid().str(55, radius=False)) - 1) < mp.mpf("1e-40")

    compare(spread, full[2])
    compare(width, full[1])
    compare(deltas[0], full[0][0])
    compare(res, partial[3])
    print(
        n + 1,
        "physical-basis comparison OK:",
        mp.nstr(width, 16),
        mp.nstr(res, 16),
        mp.nstr(deltas[0], 16),
    )


def controls():
    ctx.prec = 720
    for D, w in [(0.8, "1e-9"), (1, "1e-12")]:
        try:
            certify(128, 96, str(D), w)
        except AssertionError:
            continue
        raise RuntimeError("accepted bad bound")
    print("two overclaims rejected")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for n in [128, 256, 384]:
        check(n)
    controls()
