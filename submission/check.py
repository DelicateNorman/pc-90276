"""PC-90276. Exact local identities, sharpness controls, dual checks and ball bounds."""

from fractions import Fraction as R

import sympy as s
from flint import arb, ctx


def spin():
    a, b, c, d, m, e = s.symbols("a b c d M E", real=True)
    f = a + s.I * b
    g = c + s.I * d
    rho = a * a + b * b + c * c + d * d
    eta = c * c + d * d - a * a - b * b
    # Independent Cartesian substitution in the Dirac equations.
    # Introduce arbitrary y derivatives; solve for both x derivatives.
    fy, gy = s.symbols("fy gy", complex=True)
    fx = s.I * (e + m) * g - s.I * fy
    gx = s.I * (e - m) * f + s.I * gy
    assert s.expand(m * f - s.I * gx - gy - e * f) == 0
    assert s.expand(-s.I * fx + fy - m * g - e * g) == 0
    w = g + s.I * s.conjugate(f)
    v = g - s.I * s.conjugate(f)
    wx = gx + s.I * s.conjugate(fx)
    wy = gy + s.I * s.conjugate(fy)
    z = s.expand(2 * w * (wx - s.I * wy))
    assert (
        s.expand(
            z - 2 * m * w * s.conjugate(w) - 2 * e * eta - 4 * s.I * e * (a * c - b * d)
        )
        == 0
    )
    assert s.expand(w * s.conjugate(w) + v * s.conjugate(v) - 2 * rho) == 0
    assert s.expand(w * s.conjugate(w) - rho - 2 * (a * d + b * c)) == 0
    # Check the averaged fourth power from the Laurent constant term.
    t = s.symbols("t")
    h = (t * g + s.I * s.conjugate(f) / t) * (s.conjugate(g) / t - s.I * f * t)
    expected = rho**2 + 2 * (a * a + b * b) * (c * c + d * d)
    assert s.expand(h**2).coeff(t, 0).expand() == expected.expand()
    print(
        "Cartesian equations, divergence, curl, two phases and averaged fourth power: exact"
    )


def rectangle():
    # For h=1 on [0,1], falling linearly to zero on each adjacent
    # interval of length r, F=(h(x)^2 h(y)^2,0).
    for n in [1, 2, 4, 20, 200, 20000]:
        width = R(1, n)
        integral2 = 1 + 2 * width / 3
        integral4 = 1 + 2 * width / 5
        ratio = integral4**2 / (2 * integral2) ** 2
        assert ratio < R(1, 4)
    assert ratio > R(24999, 100000)
    # Odd-index gradient: F(x,y)=(x,y)*(1-x^2-y^2)_+.
    x, y = s.symbols("x y")
    f = 1 - x * x - y * y
    assert s.diff(y * f, x) - s.diff(x * f, y) == 0
    r = s.symbols("r")
    assert s.integrate(2 * r**3 * (1 - r * r) ** 2, (r, 0, 1)) == s.Rational(1, 12)
    print(
        "sharp rectangle test: final ratio",
        ratio,
        "; odd-index control curl 0, energy pi/12",
    )


def dual():
    t = s.symbols("t", positive=True)
    y = 3 / (1 + t + t**2)
    x = t**2 * y
    a = s.sqrt(y) * (3 - y) / 2
    b = s.Rational(3, 2) * s.sqrt(y) * (1 - t)
    # Equal intercepts at 1.
    assert s.simplify(a - s.sqrt(x) * (3 - x) / 2) == 0
    # Rebuild the two-atom cost without using the product formula.
    mass = (1 - x) / (y - x)
    d = mass * (y - 1)
    moment = mass * y ** s.Rational(3, 2) + (1 - mass) * x ** s.Rational(3, 2)
    assert s.simplify(moment - a - b * d) == 0
    poly = t**4 - t**3 - 6 * t**2 - t + 1
    assert s.simplify(s.diff(4 * a * b, t) - 27 * poly / (1 + t + t * t) ** 3) == 0
    assert s.simplify((b * d - a) / s.sqrt(y) - poly / ((t + 1) * (t**2 + t + 1))) == 0
    assert s.simplify((4 * a * b).subs(t, s.Rational(1, 3))) == s.Rational(648, 169)

    # For q=2 the mean absolute deviation controls the variance.
    u = s.symbols("u", positive=True)
    bound = (1 + 4 * u * u) ** 2 / u
    point = 1 / s.sqrt(12)
    assert s.diff(bound, u).subs(u, point).simplify() == 0
    assert s.simplify(bound.subs(u, point) - 32 * s.sqrt(3) / 9) == 0
    ctx.dps = 90
    ctx.threads = 1
    v = (1 + arb(33).sqrt()) / 2
    z = 2 / (v + (v * v - 4).sqrt())
    assert 0 < z < 1
    k3 = arb.pi() * 27 * z * (1 - z * z) / (4 * (1 + z + z * z) ** 2)
    k4 = arb.pi() * 8 / (3 * arb(3).sqrt())
    assert arb("3.01188509") < k3 < arb("3.01188510")
    assert arb("4.83679830") < k4 < arb("4.83679831")
    print(
        "dual and two-point checks exact; p=3 and 4 constants", k3.str(23), k4.str(23)
    )


if __name__ == "__main__":
    assert __debug__
    spin()
    rectangle()
    dual()
    print("PASS")
