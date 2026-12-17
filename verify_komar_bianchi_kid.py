#!/usr/bin/env python3
"""Coordinate-level SymPy and NumPy verification for PC-2457.

Computes all 64 Levi-Civita connection coefficients and all 16 Ricci and Einstein
tensor components of the rotating Weyl-Lewis-Papapetrou metric (1) from first
principles, verifies the contracted-Bianchi Cauchy-Riemann divergence (14) with
nonvanishing frame dragging, checks the maximal-slice ADM constraints, Beig-Chrusciel
Killing initial data equations, spatial Komar mass and spin flux divergences,
sphere-lift asymptotics, Keplerian trapping margins, and Kerr Smarr-Komar calibration.
"""
from itertools import product

import numpy as np
import sympy as s

R = s.Rational
pi = s.pi
t, y, th, phi = coords = s.symbols("t y theta phi", real=True)
I = range(4)


def field(name):
    return s.Function(name)(y, th)


def zero(tag, expr):
    if expr != 0:
        rem = s.cancel(s.together(expr))
        if rem != 0:
            raise AssertionError((tag, rem))


def yes(tag, condition):
    if not condition:
        raise AssertionError(tag)


def geometry(g, xx):
    """Levi-Civita connection and Ricci, summing over all coordinates."""
    m = len(xx)
    ii = range(m)
    inverse = g.inv().applyfunc(s.cancel)
    yes("inverse", (g * inverse - s.eye(m)).applyfunc(s.cancel) == s.zeros(m))
    G = {
        (a, b, c): s.expand(
            sum(
                inverse[a, d] * (g[d, c].diff(xx[b]) + g[b, d].diff(xx[c]) - g[b, c].diff(xx[d])) / 2
                for d in ii
            )
        )
        for a, b, c in product(ii, repeat=3)
    }
    ric = s.Matrix(
        m,
        m,
        lambda a, b: s.expand(
            sum(
                G[c, a, b].diff(xx[c])
                - G[c, a, c].diff(xx[b])
                + sum(G[c, c, d] * G[d, a, b] - G[c, b, d] * G[d, a, c] for d in ii)
                for c in ii
            )
        ),
    )
    yes("Ricci symmetry", ric == ric.T)
    return inverse, G, ric


# N, L, B are the lapse, sqrt(X), exp(q). They are independent functions.
N, L, B, W = map(field, ("N", "L", "B", "W"))
sigma = N * L
eta = s.diag(-1, 1, 1, 1)
co = s.diag(N, B, B, L)
co[3, 0] = -L * W
g = co.T * eta * co
zero("det g", g.det() + sigma**2 * B**4)
gi, Gamma, ric = geometry(g, coords)
scalar = s.expand((gi * ric).trace())
einstein = (ric - g * scalar / 2).applyfunc(s.expand)
rho, p, P, j = s.symbols("rho p P j")
Tframe = s.diag(rho, p, p, P)
Tframe[0, 3] = Tframe[3, 0] = -j
T = co.T * Tframe * co
tr = s.expand((gi * T).trace())
zero("trace T", tr + rho - 2 * p - P)
H = (ric - 8 * pi * (T - g * tr / 2)).applyfunc(s.expand)
E = (einstein - 8 * pi * T).applyfunc(s.expand)
n = co.inv()[:, 0]
kt = s.eye(4)[:, 0]
ka = s.eye(4)[:, 3]
zero("Komar integrand", (2 * n.T * (T - tr * g / 2) * kt)[0] - N * (rho + 2 * p + P) - 2 * W * L * j)
zero("axial source", (n.T * T * ka)[0] + L * j)
pp, vy, vt, vf = s.symbols("p0 vy vt vf")
mom = co.inv() * s.Matrix([pp, vy, vt, vf])
cov = g * mom
zero("particle energy", cov[0] + N * pp + W * L * vf)
zero("axial momentum", cov[3] - L * vf)
zero("current sign", (n.dot(cov) * cov.dot(ka) / L) / pp + vf)
print(
    "Full 4D connection",
    len(Gamma),
    "entries,",
    sum(v != 0 for v in Gamma.values()),
    "nonzero. Ricci",
    len(ric),
    "scalar and Einstein",
    len(einstein),
    "computed.",
)


def check_divergence():
    # Keep the two connection actions separate, including g^{t phi}.
    A, C = field("A0"), field("B0")
    h = s.zeros(4)
    h[1, 1], h[2, 2], h[1, 2], h[2, 1] = A / sigma, -A / sigma, C / sigma, C / sigma
    zero("trace h", (gi * h).trace())
    target = [0, A.diff(y) + C.diff(th), C.diff(y) - A.diff(th), 0]
    for i in I:
        partial = sum(gi[a, c] * h[a, i].diff(coords[c]) for a, c in product(I, repeat=2))
        slot1, slot2 = {}, {}
        for a, c, d in product(I, repeat=3):
            slot1[a, c, d] = -gi[a, c] * Gamma[d, c, a] * h[d, i]
            slot2[a, c, d] = -gi[a, c] * Gamma[d, c, i] * h[a, d]
        base = sum(v for (a, c, d), v in slot1.items() if a in (1, 2))
        orbit = sum(v for (a, c, d), v in slot1.items() if a in (0, 3))
        off = sum(v for (a, c, d), v in slot1.items() if a != c)
        if i in (1, 2):
            yes("off-diagonal terms present", s.expand(off) != 0)
        for d in (1, 2):
            # Each entry is the coefficient of h[d,i]/B^2 in slot 1.
            x = coords[d]
            m = L**2 / N**2
            parts = {
                (0, 0): N.diff(x) / N - m * W**2 * L.diff(x) / L - m * W * W.diff(x),
                (0, 3): m * W**2 * L.diff(x) / L + m * W * W.diff(x) / 2,
                (3, 0): m * W**2 * L.diff(x) / L + m * W * W.diff(x) / 2,
                (3, 3): (1 - m * W**2) * L.diff(x) / L,
            }
            for (a, c), val in parts.items():
                zero(("orbit contraction", i, d, a, c), B**2 * slot1[a, c, d] - val * h[d, i])
        zero(("first base", i), base)
        zero(
            ("first orbit", i),
            orbit - sum(sigma.diff(coords[d]) * h[d, i] for d in (1, 2)) / (B**2 * sigma),
        )
        zero(("second slot", i), sum(slot2.values()))
        div = partial + sum(slot1.values()) + sum(slot2.values())
        zero(("div", i), B**2 * sigma * div - target[i])
    print("Eq (14) PASS, all 4 components, 2 x 4^4 connection terms, free W.")


check_divergence()


def check_equations():
    # Only now impose (1) and (2) by the chain rule at a free interior point.
    # a=coth(y), c=csch(y), d=cot(theta). N,L,B values remain arbitrary.
    a, c, d = s.symbols("a c d")
    u, b, h = map(field, ("u", "b", "s"))
    grad0 = {y: a, th: d}

    def dot(f, k):
        return sum(f.diff(i) * k.diff(i) for i in (y, th))

    def drift(f):
        return sum(grad0[i] * f.diff(i) for i in (y, th))

    Q = (L / N) ** 2 * dot(W, W)
    lap = {
        b: 16 * pi * B**2 * p - dot(b, b) - 2 * drift(b),
        u: 4 * pi * B**2 * (rho + 2 * p + P) + Q / 2 - dot(b, u) - c * b.diff(y) - drift(u),
        W: -3 * dot(b, W)
        + 4 * dot(u, W)
        - 16 * pi * B**2 * N * j / L
        - 3 * drift(W)
        + 4 * c * W.diff(y),
        h: -2 * c * u.diff(y) - dot(u, u) + 8 * pi * B**2 * P + 3 * Q / 4,
    }
    # log R0' = coth(y) - csch(y), log N0' = csch(y).
    chain = {}
    for f, delta, dy, dt in [(N, u, c, 0), (L, b - u, a - c, d), (B, h - u, a - c, 0)]:

        def bgdiff(v, i):
            return (
                -(c**2) * s.diff(v, a) - a * c * s.diff(v, c)
                if i == y
                else -(1 + d**2) * s.diff(v, d)
            )

        base = {y: dy, th: dt}
        log1 = {i: delta.diff(i) + base[i] for i in (y, th)}
        for i in (y, th):
            chain[f.diff(i)] = f * log1[i]
            for k in (y, th):
                chain[f.diff(i, k)] = f * (log1[i] * log1[k] + delta.diff(i, k) + bgdiff(base[i], k))

    def on_shell(expr):
        res = s.expand(
            expr.xreplace(chain).xreplace({f.diff(y, 2): v - f.diff(th, 2) for f, v in lap.items()})
        )
        yes("no higher powers of coth", s.degree(res, a) <= 2)
        return s.expand(res.xreplace({a**2: 1 + c**2}))

    zero("trace equation", on_shell(scalar + 8 * pi * tr))

    # Isolate all of (15), including the nonsingular remainder, independently
    # of the field substitution by using the actual 4D R_ab.
    def regular(i, k):
        return (
            -b.diff(i, k)
            - b.diff(i) * b.diff(k)
            + h.diff(i) * b.diff(k)
            + h.diff(k) * b.diff(i)
            - 2 * u.diff(i) * u.diff(k)
            + L**2 * W.diff(i) * W.diff(k) / (2 * N**2)
        )

    yy = (
        (regular(y, y) - regular(th, th)) / 2
        + a * h.diff(y)
        - 2 * c * u.diff(y)
        + d * (b.diff(th) - h.diff(th))
    )
    yt = regular(y, th) + d * (h.diff(y) - b.diff(y)) + a * h.diff(th) - 2 * c * u.diff(th)
    residual = s.zeros(4)
    residual[1, 1], residual[2, 2], residual[1, 2], residual[2, 1] = yy, -yy, yt, yt
    for label, mat in (("H", H), ("G-8piT", E)):
        for i, k in product(I, repeat=2):
            zero((label, i, k), on_shell(mat[i, k] - residual[i, k]))
        zero((label, "base trace"), on_shell(mat[1, 1] + mat[2, 2]))
    # Leading residues, using a,c ~ 1/y and cot(theta) ~ +/-1/distance.
    # First subtract the regular terms so free derivatives are kept fixed.
    zero(
        "horizon residue",
        (yt - regular(y, th)).subs({a: 1, c: 1, d: 0}) - h.diff(th) + 2 * u.diff(th),
    )
    zero("axis residue", yy.diff(d) - b.diff(th) + h.diff(th))
    print("Eq (2) PASS, R=-8*pi*tr(T). H and G-8*pi*T each leave exactly (15).")


check_equations()


def check_slice():
    hh = g[1:, 1:]
    hi, conn, curv = geometry(hh, coords[1:])
    ii = range(3)
    dx = coords[1:]
    K = s.Matrix(3, 3, lambda i, k: -N * Gamma[0, i + 1, k + 1])
    K = K.applyfunc(s.expand)
    zero("maximal", (hi * K).trace())
    Omega = s.Symbol("Omega", real=True)
    shift = s.Matrix([0, 0, -W])
    corot = shift + s.Matrix([0, 0, Omega])
    axial = s.Matrix([0, 0, 1])

    def lie(Y, m, i, k):
        return sum(
            Y[l] * m[i, k].diff(dx[l]) + Y[l].diff(dx[i]) * m[l, k] + Y[l].diff(dx[k]) * m[i, l]
            for l in ii
        )

    for i, k in product(ii, repeat=2):
        zero(
            "K sign",
            K[i, k] + L**2 / (2 * N) * (int(i == 2) * W.diff(dx[k]) + int(k == 2) * W.diff(dx[i])),
        )
        for m in (hh, K):
            zero("axial KID", lie(axial, m, i, k))
        zero("first KID", lie(corot, hh, i, k) - 2 * N * K[i, k])
        hess = N.diff(dx[i], dx[k]) - sum(conn[l, i, k] * N.diff(dx[l]) for l in ii)
        zero(
            "second KID with Ricci correction",
            lie(corot, K, i, k)
            - hess
            + N * (curv[i, k] - 2 * (K * hi * K)[i, k] - ric[i + 1, k + 1]),
        )
    zero("Hamiltonian", (hi * curv).trace() - (hi * K * hi * K).trace() - 2 * (n.T * einstein * n)[0])

    def divergence(covector):
        vec = (hi * covector).applyfunc(s.expand)
        return sum(vec[i].diff(dx[i]) + sum(conn[i, i, l] * vec[l] for l in ii) for i in ii)

    for i in ii:
        divK = sum(
            hi[k, l]
            * (
                K[i, k].diff(dx[l])
                - sum(conn[m, l, i] * K[m, k] + conn[m, l, k] * K[i, m] for m in ii)
            )
            for k, l in product(ii, repeat=2)
        )
        zero("momentum", divK + (n.T * ric)[i + 1])
    # Exterior orientation is toward increasing y at BOTH evaluation surfaces.
    flux = s.Matrix([N.diff(x) for x in dx]) - K * shift
    zero("mass divergence", divergence(flux) - (n.T * ric * kt)[0])
    zero("spin divergence", divergence(K * axial) + (n.T * ric * ka)[0])
    # The radial derivative of W is free on a surface of fixed W.
    zero(
        "shift coefficient",
        flux[0].xreplace({W: Omega, W.diff(y): s.Symbol("wy")})
        - N.diff(y)
        + Omega * L**2 * s.Symbol("wy") / (2 * N),
    )
    print("ADM constraints, two KIDs, Komar flux divergences and signs PASS.")


check_slice()


def strip():
    # Use h=exp(y) to keep exact differentiation rational.
    h = s.Symbol("h", positive=True)

    def dy(f):
        return h * f.diff(h)

    sh = (h - 1 / h) / 2
    ch = (h + 1 / h) / 2
    radius = 1 + ch
    lapse = (h - 1) / (h + 1)
    psi = s.factor((2 / radius) ** 3)
    D = 1 - psi
    weight = s.factor(sh**3 / lapse**4)
    J = s.factor(weight * D**2)
    b0 = s.factor((3 * ch - 4) / sh)
    zero("background dlogN", dy(lapse) / lapse - 1 / sh)
    zero("background dlogR", dy(radius) / radius - (ch - 1) / sh)
    zero("background dlogH", dy(weight) / weight - b0)
    zero("H psi'", weight * dy(psi) + 24)
    z = s.Function("z")(h, th)

    def op(f, b):
        return dy(dy(f)) + b * dy(f) + f.diff(th, 2) + 3 * s.cot(th) * f.diff(th)

    zero("D_W psi", op(psi, b0))
    zero("D_W D", op(D, b0))
    zero("Eq (4)", op(psi + D * z, b0) - D * op(z, s.cancel(dy(J) / J)))
    for f, k, num in [(weight, -1, 16), (D, 2, R(3, 4)), (J, 3, 9)]:
        zero(("face coefficient", k), s.limit(s.cancel(f / (h - 1) ** k), h, 1) - num)
        zero(("parity", k), f.subs(h, 1 / h) - (-1 if k % 2 else 1) * f)
    zero("L drift", s.limit(s.cancel((h - 1) * dy(J) / J), h, 1) - 3)
    zero("neck shift", s.cancel(dy(dy(psi))).subs(h, 1) + R(3, 2))
    zero("lift", s.series(y * s.cosh(y) / s.sinh(y), y, 0, 5).coeff(y, 2) - R(1, 3))
    bar = s.cosh(y / 2) * s.cos((th - pi / 2) / 2)
    zero("PL harmonic", bar.diff(y, 2) + bar.diff(th, 2))
    zero("PL minimum", bar.subs({th: 0, y: 0}) - s.sqrt(2) / 2)
    # Dirichlet supersolution away from its two downward slope jumps.
    for rate in (0, R(3, 4)):
        c = R(7, 8)
        sup = s.exp(-rate * y) * s.cos(c * (th - pi / 2))
        zero("strip estimate", -sup.diff(y, 2) - sup.diff(th, 2) - (c * c - rate**2) * sup)
        yes("strict domination", rate < c < 1)
    r = s.Symbol("r", positive=True)
    U = s.Function("U")(r, th)
    flat = U.diff(r, 2) + 2 * U.diff(r) / r + (U.diff(th, 2) + s.cot(th) * U.diff(th)) / r**2
    d3 = (
        r * (r * U.diff(r)).diff(r) + ch / sh * r * U.diff(r) + U.diff(th, 2) + s.cot(th) * U.diff(th)
    )
    zero("Eq (13) log radius", d3 - r * r * flat - (ch / sh - 1) * r * U.diff(r))
    zero("q prefactor", radius.subs(h, 2 * r) / r - (1 + 1 / r + 1 / (4 * r**2)))
    u, b, q = s.symbols("u b s")
    spatial_volume = (B**2 * L / (r**3 * s.sin(th))).subs(
        {B: radius * s.exp(-u + q), L: radius * s.sin(th) * s.exp(b - u)}
    )
    zero("volume", spatial_volume - (radius / r) ** 3 * s.exp(b - 3 * u + 2 * q))
    zero("residual drift", ch / sh - 1 - 2 / (h**2 - 1))
    print("Eq (4), lifts, barriers, log radius PASS. H ~ 16/y, D ~ 3 y^2/4, HD^2 ~ 9 y^3.")


def phase():
    x = s.Symbol("x", positive=True)
    inner = R(49, 100) ** 2 / (2 * x**2) - R(23, 20) / x - R(3, 50)
    outer = -R(23, 20) / x - R(3, 50)
    zero("inner derivative", x**3 * inner.diff(x) - (R(23, 20) * x - R(49, 100) ** 2))
    zero("outer derivative", x**2 * outer.diff(x) - R(23, 20))
    lo = inner.subs(x, R(3, 50))
    hi = outer.subs(x, 18)
    yes("margins", R(23, 20) * R(3, 50) < R(49, 100) ** 2 and lo > 0 and hi > -R(1, 5))
    K, v, rr = s.symbols("K v R", positive=True)
    gamma = s.sqrt(1 + (2 * K + v**2) / rr)
    e = rr * (N * gamma + W * L * v / s.sqrt(rr) - 1)
    ell = L * v / rr
    jac = s.Matrix([e, ell]).jacobian([K, v]).det()
    zero("Jacobian", jac - N * L / (gamma * rr))
    vals = [
        R(3, 4) + a - d - R(13, 20) ** 2 / 2 for a, d in product([0, R(3, 20)], [-R(1, 20), R(1, 20)])
    ]
    yes("K limits", R(2, 5) < min(vals) <= max(vals) < R(4, 5))
    # Complement the exact leading checks by finite-radius inversion at x=1.
    a, d, sign, ww, rr0, bb = np.meshgrid(
        [0, 0.15], [-0.05, 0.05], [-1, 1], [-1, 1], [1.0e3, 1.0e4, 1.0e5], [-1, 1], indexing="ij"
    )
    nn = (2 * rr0 - 1) / (2 * rr0 + 1) * np.exp((d - a) / rr0)
    ll = (rr0 + 1 + 0.25 / rr0) * np.exp((a - d) / rr0 + bb / rr0**2)
    spin = ww * rr0 ** (-3.5)
    vel = 0.65 * sign * rr0 / ll
    g0 = (1 - 0.25 / rr0 - spin * np.sqrt(rr0) * sign * 0.65) / nn
    kval = (rr0 * (g0**2 - 1) - vel**2) / 2
    yes("finite checks", np.all((kval > 0.4) & (kval < 0.8) & (nn * ll / (g0 * rr0) > 0.99)))
    reconstructed = rr0 * (
        nn * np.sqrt(1 + (2 * kval + vel**2) / rr0) + spin * ll * vel / np.sqrt(rr0) - 1
    )
    np.testing.assert_allclose(reconstructed, -0.25, rtol=0, atol=1e-9)
    print(
        "Trapping bounds",
        lo,
        hi,
        "K range",
        min(vals),
        max(vals),
        "Jacobian and",
        kval.size,
        "finite inversions PASS.",
    )


strip()
phase()


def horizons():
    eps = s.Symbol("epsilon", positive=True)
    z0, u0, h0, b0 = s.symbols("z0 u0 s0 b0")
    # Free smooth values on the sphere. Each tends uniformly to 0 at least
    # as fast as epsilon. Surface density includes the polar sin(theta).
    ny = s.exp(u0) / 2
    area_radius = 2 * s.exp(h0 - u0)
    Lh = 2 * s.sin(th) * s.exp(b0 - u0)
    dA = area_radius * Lh
    wyy = -R(3, 2) * eps * (1 - z0)
    Kyphi = -(Lh**2) * wyy / (2 * ny)
    kappa = ny / area_radius
    zero("kappa", s.simplify(kappa - s.exp(2 * u0 - h0) / 4))
    shell = Kyphi / area_radius * dA / (8 * pi)
    zero(
        "horizon density",
        s.simplify(shell - 3 * eps * (1 - z0) * s.exp(3 * b0 - 4 * u0) * s.sin(th) ** 3 / (2 * pi)),
    )
    origin = {u0: 0, h0: 0, z0: 0, b0: 0}
    zero("J_H", 2 * pi * s.integrate(shell.subs(origin), (th, 0, pi)) - 4 * eps)
    zero("Schwarzschild flux", s.integrate((kappa * dA).subs(origin), (th, 0, pi)) / 2 - 1)
    # Exact Kerr in Boyer-Lindquist r, M=1. Compute the horizon J from W_r
    # rather than assuming its sign or feeding it into the horizon integral.
    a, r, h, c = s.symbols("a r h c", real=True)
    delta = r**2 - 2 * r + a**2
    sig = r**2 + a**2 * c**2
    area = (r**2 + a**2) ** 2 - a**2 * delta * (1 - c**2)
    omega = 2 * a * r / area
    X = area * (1 - c**2) / sig
    # (out^r/N)*sqrt(det g_S)/sin(theta) = area/sig. c=cos(theta).
    density = -X * area / (8 * sig) * omega.diff(r)

    def at_h(expr):
        return s.cancel(expr.subs(r, h).subs(a**2, h * (2 - h)))

    zero("Kerr Omega", at_h(omega / a) - 1 / (2 * h))
    zero("Kerr area", at_h(area) - 4 * h**2)
    # d_c of this rational primitive equals d(J/a)/dc.
    primitive = (h * (h + 1) * c - h * (h - 1) * c**3) / (2 * (h**2 + h * (2 - h) * c**2))
    zero("Kerr J integrand", at_h(s.cancel(density / a)) - primitive.diff(c))
    zero("Kerr J/a", primitive.subs(c, 1) - primitive.subs(c, -1) - 1)
    rp = 1 + s.sqrt(1 - a**2)
    Om = a / (2 * rp)
    kap = (rp - 1) / (2 * rp)
    areaH = 8 * pi * rp
    zero("exact vacuum Smarr", kap * areaH / (4 * pi) + 2 * Om * a - 1)
    zero("slow Kerr Omega", s.series(Om, a, 0, 3).removeO() - a / 4)
    zero("slow Kerr spin", s.limit(a / Om, a, 0) - 4)
    zero("slow Kerr mass correction", s.limit((kap * areaH / (4 * pi) - 1) / a**2, a, 0) + R(1, 2))
    nodes, weights = np.polynomial.legendre.leggauss(64)
    func = s.lambdify((a, r, c), density, "numpy")
    spins = np.array([-0.99, -0.8, -0.1, 1.0e-6, 0.2, 0.95, 0.999])
    rp0 = 1 + np.sqrt(1 - spins**2)
    test = func(spins[:, None], rp0[:, None], nodes[None, :]) @ weights
    np.testing.assert_allclose(test, spins, rtol=1.0e-12, atol=1.0e-15)
    print("J_H/epsilon -> 4, Schwarzschild flux 1, exact Kerr J=a and Smarr PASS.")
    print(f"Kerr quadrature max absolute spin error {max(abs(test - spins)):.3g}")


def tolerances():
    d = R(1, 100)
    bounds = [
        D * (n0 * (1 + stress) + 2 * shift * j0)
        for D, n0, stress, shift, j0 in product(
            [1 - d, 1 + d], [1 - d, 1 + d], [0, d], [-d, d], [-1, 1]
        )
    ]
    yes("multiaffine extrema", min(bounds) >= R(9, 10) and max(bounds) <= R(11, 10))
    total, tol = R(3, 20), R(1, 50)
    yes("integrated box", total / 10 < tol)
    frac = (total - tol) / (total - tol + 1 + tol)
    yes("benchmark", frac == R(13, 115) > R(1, 10) and total / (1 + total) == R(3, 23))
    print(
        "Density factors",
        min(bounds),
        max(bounds),
        "finite fraction >=",
        frac,
        "limit",
        total / (1 + total),
    )


horizons()
tolerances()
print("PASS. Symbolic identities, exact bounds and numerical cross-checks only.")
