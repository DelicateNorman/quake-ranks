"""Rational sign checker for the limiting coefficient in Section 10 only."""

from fractions import Fraction as Q
from math import factorial, isqrt
import json
import re
from pathlib import Path
import sys

N = 36


def alt(term):
    first = sum(term(i) for i in range(N))
    second = first + term(N)
    return min(first, second), max(first, second)


def pi():
    def atan(x):
        return alt(lambda j: (-1) ** j * x ** (2 * j + 1) / (2 * j + 1))

    a, b = atan(Q(1, 5))
    c, d = atan(Q(1, 239))
    return 16 * a - 4 * d, 16 * b - 4 * c


def root(x):
    scale = 10**40
    i = isqrt(x.numerator * scale**2 // x.denominator)
    return Q(i, scale), Q(i + 1, scale)


def transform(b):
    # ghat = 1-exp(b)*(sqrt(pi*b)-2*b*integral_0^1 exp(-b*t^2) dt)
    pl, pu = pi()
    ul, uu = alt(lambda j: (-b) ** j / (factorial(j) * (2 * j + 1)))
    el = sum(b**j / factorial(j) for j in range(N))
    eu = el + b**N / factorial(N) / (1 - b / (N + 1))
    lo = root(pl * b)[0] - 2 * b * uu
    hi = root(pu * b)[1] - 2 * b * ul
    if not 0 < b <= 1 or not 0 < lo < hi:
        raise ValueError("outside the transform bounds")
    return 1 - eu * hi, 1 - el * lo


def score():
    # log(2)=2 atanh(1/3); positive tail has ratio at most 1/9.
    x = Q(1, 3)
    total = sum(x ** (2 * j + 1) / (2 * j + 1) for j in range(N))
    upper = total + x ** (2 * N + 1) / (2 * N + 1) / (1 - x * x)
    return Q(1, 12), 4 * upper - Q(5, 4)


def unique(pairs):
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError("duplicate keys")
    return result


def evaluate(raw):
    rec = json.loads(raw, object_pairs_hook=unique)
    if type(rec) is not dict or set(rec) != {
        "S",
        "full",
        "tenth",
        "laplace_full",
        "laplace_tenth",
    }:
        raise ValueError("fields")

    def contains(key, lo, hi, sign=1):
        interval = rec[key]
        if (
            type(interval) is not list
            or len(interval) != 2
            or not all(
                type(x) is str and re.fullmatch(r"-?0[.][0-9]{1,20}", x)
                for x in interval
            )
        ):
            raise ValueError(key + ": two decimal strings required")
        a, b = map(Q, interval)
        if not (-1 < a < lo < hi < b < 1 and (a > 0 if sign > 0 else b < 0)):
            raise ValueError(key + ": sign or enclosure")

    lower, upper = score()
    contains("S", lower, upper)
    out = {}
    for key, r, direction in [("full", Q(1), 1), ("tenth", Q(1, 10), -1)]:
        g0, g1 = transform(r)
        contains("laplace_" + key, g0, g1)
        f0 = Q(32, 25) * r * lower - g1 / 5
        f1 = Q(32, 25) * r * upper - g0 / 5
        contains(key, f0, f1, direction)
        out[key] = [float(x) for x in [g0, g1, f0, f1]]
    return out


if __name__ == "__main__":
    file = (
        Path(sys.argv[1])
        if len(sys.argv) > 1
        else Path(__file__).with_name("signs.json")
    )
    try:
        out = evaluate(file.read_text())
    except (ValueError, OSError) as exc:
        sys.exit(f"REJECT: {exc}")
    print("PASS: limiting signs only. Rounded display: transform bounds, F bounds")
    for key, row in out.items():
        print(key, *[f"{v:.12f}" for v in row])
