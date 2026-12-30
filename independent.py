"""Exact polynomial and wave checks plus numerical integration on a finite chain."""

import json
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp


def require(ok):
    if not ok:
        raise ArithmeticError("independent check failed")


def curve():
    data = json.loads(Path(__file__).with_name("bounds.json").read_text())
    x, z = sp.symbols("x z")
    numerator = (
        62000
        - 107290 * x
        + 85903 * x**2
        - 12427 * x**3
        - 63221 * x**4
        + 90165 * x**5
        - 55151 * x**6
    )
    require(sp.Poly(numerator, x).all_coeffs()[::-1] == data["P"])
    p = numerator / 100000
    r = (
        (sp.diff(x * p, x, 2) / 6 - 3 * x / 2) * p
        + sp.Rational(2, 9)
        - sp.Rational(1, 10000)
    )
    require(p.subs(x, 0) == sp.Rational(31, 50) and p.subs(x, 1) < 0)
    # Recover each row from 12 rational function values by interpolation.
    for j, row in enumerate(data["rows"]):
        points = []
        for k in range(12):
            arg = sp.Rational(j + (j + 1) * k, 8 * (1 + k))
            value = 18 * 10**10 * (8 * (1 + k)) ** 11 * r.subs(x, arg)
            points.append((k, value))
        actual = sp.Poly(sp.interpolate(points, z), z).all_coeffs()[::-1]
        require(actual == row and all(c > 0 for c in actual))
    print("Rational interpolation agrees on all 8 rows.")


def waves():
    y, t = sp.symbols("y t", real=True)
    pi = sp.pi
    a = pi * sp.sqrt(sp.Rational(5, 3))
    c = 4 * pi**2 / 3
    lam = 64 * pi**2 * a / 9
    u = -sp.exp(a * y + lam * t) * sp.sin(3 * pi * y)
    g = sp.sin(pi * y)
    for wave in [g**2, u]:
        require(
            sp.simplify(
                sp.diff(wave, t) + c * sp.diff(wave, y) + sp.diff(wave, y, 3) / 3
            )
            == 0
        )
    w = -sp.exp(a * y + lam * t) * (1 + 2 * sp.cos(2 * pi * y)) / 2
    require(sp.expand_trig(2 * g * w - u).simplify() == 0)
    for end in (0, 1):
        shift = (-w / sp.diff(g, y)).subs(y, end)
        require(
            sp.simplify(shift - (-1) ** end * 3 * sp.exp(lam * t + a * end) / (2 * pi))
            == 0
        )
        require(
            sp.simplify((sp.diff(w, y, 2) + shift * sp.diff(g, y, 3)).subs(y, end)) == 0
        )
    h = sp.Function("h")(y, t)
    psi = h**2
    f = psi**2
    flux = c * f + 4 * f * sp.diff(h, y, 2) / (3 * h)
    require(
        sp.expand(
            sp.diff(f, t)
            + sp.diff(flux, y)
            - 2 * psi * (sp.diff(psi, t) + c * sp.diff(psi, y) + sp.diff(psi, y, 3) / 3)
        )
        == 0
    )
    r = sp.Symbol("r")
    defect = (r**5 - (r - 1) ** 5) * ((r + 1) ** 5 - r**5) - 25 * r**8
    require(sp.expand(defect) == 10 * r**4 - 5 * r**2 + 1)
    q = sp.Symbol("q")
    average = 2 * sp.sqrt(1 + q**8 * defect.subs(r, 1 / q) / 25)
    require(sp.series(average, q, 0, 6).removeO() == 2 + 2 * q**4 / 5)
    ell = sp.Symbol("ell", positive=True)
    phi = ell / 2 + pi**2 / (3 * ell**2)
    require(sp.simplify(sp.diff(phi, ell).subs(ell, c ** sp.Rational(1, 3))) == 0)
    require(
        sp.simplify(
            phi.subs(ell, c ** sp.Rational(1, 3)) - 3 * c ** sp.Rational(1, 3) / 4
        )
        == 0
    )
    print(
        "Exact identities passed for the moving zeros, waves, flux, cell boundary and strip minimum."
    )


def integrate(n, width):
    # The right edge travels from 0 to n+width. Each step advances it by one.
    theta = np.pi / width
    v = np.sin(2 * theta) / theta
    factor = np.sqrt(8 / (3 * width))
    x = np.zeros(n + 1)
    x[0] = 1
    err = 0.0
    for k in range(n + width):
        sites = np.arange(k - width + 1, k + 1)
        dest = np.clip(sites, 0, n)
        cuts = (sites[:-1] >= 0) & (sites[:-1] < n)
        cut_indices = sites[:-1][cuts]

        def state(r, dest=dest):
            b = factor * np.sin(theta * (np.arange(1, width + 1) - r)) ** 2
            if r == 0:
                b[-1] = 0
            if r == 1:
                b[0] = 0
            folded = np.sqrt(np.bincount(dest, weights=b**2, minlength=n + 1))
            return b, folded

        def rhs(r, amplitude, state=state, cuts=cuts, cut_indices=cut_indices):
            b, folded = state(r)
            current = np.zeros(n)
            current[cut_indices] = (b[:-1] * b[1:] - b[0] * b[-1])[cuts]
            denom = folded[:-1] * folded[1:]
            controls = np.divide(current, denom, out=np.zeros(n), where=denom > 0)
            require(controls.min() >= -1e-12 and controls.max() <= 1 + 1e-12)
            dx = np.zeros(n + 1)
            dx[1:] += controls * amplitude[:-1]
            dx[:-1] -= controls * amplitude[1:]
            return dx / v

        ode = solve_ivp(
            rhs,
            (0, 1),
            x,
            method="DOP853",
            rtol=2e-13,
            atol=2e-15,
            t_eval=[0.25, 0.5, 0.75, 1.0],
        )
        require(ode.success)
        for r, value in zip(ode.t, ode.y.T):
            err = max(err, np.linalg.norm(value - state(r)[1]))
        x = ode.y[:, -1]
    target = np.zeros(n + 1)
    target[-1] = 1
    err = max(err, np.linalg.norm(x - target))
    require(err < 1e-10)
    print(f"n={n:2d}, L={width:2d}, maximum sampled 2-norm error {err:.2e}")


if __name__ == "__main__":
    curve()
    waves()
    for pair in [(1, 3), (3, 8), (8, 3), (12, 6), (21, 9)]:
        integrate(*pair)
