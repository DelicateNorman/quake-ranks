"""Nonrigorous independent quadrature / kernel checks. No ETAS data fitted."""

import mpmath as m
import numpy as np
from scipy.special import roots_legendre

m.mp.dps = 60
n = m.mpf("0.5")


# Independent evaluation of the conditional-expectation lower bound:
# Given depth j and direct uniform value u, all older values have maximum V.
# P(V<v | J>=1)=(1-n)/(1-n*v), including an atom at zero.
def proj(w):
    return w * (1 - n * w) - (1 - w)


# Given U=u, average the contribution of W=max(u,V) times H=2u-1.
def integrand(u):
    atom = proj(u) * (1 - n) / (1 - n * u)
    cont = m.quad(lambda w: proj(w) * (1 - n) * n / (1 - n * w) ** 2, [u, 1])
    return n * (2 * u - 1) * (atom + cont)


lo = m.quad(integrand, [0, 1])


# For the upper bound pretend g/R is a Bernoulli with its given mean,
# conditional on the maximum. The extreme conditional second moment:
def extreme(w):
    return (
        n
        * (1 - n)
        * ((1 - n * w) * (2 * w - 1) ** 2 + n * w * (1 - w) ** 2)
        / (1 - n * w) ** 2
    )


hi = m.quad(extreme, [0, 1])
print(
    "score by parent projection and Bernoulli envelope:", m.nstr(lo, 26), m.nstr(hi, 26)
)
assert abs(lo - 1 / m.mpf(12)) < m.mpf("1e-48")
assert abs(hi - (2 * m.log(2) - m.mpf("1.25"))) < m.mpf("1e-48")
for r in [1, m.mpf(".1")]:
    # Delay inverse CDF
    g = m.quad(lambda u: m.exp(-r * (1 / u**2 - 1)), [0, m.mpf(".5"), 1])
    bounds = [m.mpf(32) / 25 * r * w - g / 5 for w in [lo, hi]]
    print(
        "retained", r, "transform", m.nstr(g, 26), "F", *[m.nstr(x, 22) for x in bounds]
    )
    assert bounds[0] > 0 if r == 1 else bounds[1] < 0

# Independent finite-dimensional computation with quadrature in the parent
# rank u=1-exp(-epsilon*x). The rows integrate k(y) K_x(dy).
for eps in [1 / 2, 1 / 3, 1 / 8, 1 / 16]:
    for theta in [0, 0.65, 0.99]:
        a, b = roots_legendre(48)
        u = (a + 1) * 0.5
        h = 2 * u - 1
        v = 1 - 2 * (1 - u) ** round(1 / eps)
        M = 0.8 * (1 + theta * np.outer(h, v)) * (b * 0.5)
        control = np.full_like(h, 0.8)
        assert np.max(abs((b * 0.5) @ M - (b * 0.5) * control)) < 2e-14
        # Transfer signed scores through all generations by inversion.
        z = np.linalg.solve(np.eye(len(u)) - M, h)
        expected = h / (1 - 0.8 * theta * (2 * eps / ((1 + eps) * (1 + 2 * eps))))
        err = np.max(abs(z - expected))
        assert err < 2e-13
        print("transfer", eps, theta, "max error %.2g" % err)
