#!/usr/bin/env python3
"""Exact checks of the stationary metric identities. Only the standard library is used.

The coefficient ring is the ring of Laurent polynomials over the rationals.
The basic functions are N, L, B, W where N=exp(nu), L=exp(lambda),
B=exp(q). Jets of nu, lambda, q and W up to order two are independent
generators. The coordinates are ordered t, phi, y, theta.
"""
from fractions import Fraction as F

ONE = (0,) * 24


class Poly(dict):
    def __add__(self, other):
        out = Poly(self)
        for m, c in poly(other).items():
            out[m] = out.get(m, 0) + c
            if not out[m]:
                del out[m]
        return out

    __radd__ = __add__

    def __neg__(self):
        return Poly((m, -c) for m, c in self.items())

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        out = Poly()
        for m, c in self.items():
            for n, d in poly(other).items():
                key = tuple(i + j for i, j in zip(m, n))
                out[key] = out.get(key, 0) + c*d
                if not out[key]:
                    del out[key]
        return out

    __rmul__ = __mul__

    def __pow__(self, power):
        if power < 0:
            (m, c), = self.items()
            if c != 1:
                raise ArithmeticError
            return Poly({tuple(power*j for j in m): F(1)})
        out = poly(1)
        for _ in range(power):
            out *= self
        return out


def poly(x):
    if isinstance(x, Poly):
        return x
    return Poly({ONE: F(x)}) if x else Poly()


def var(i):
    return Poly({ONE[:i] + (1,) + ONE[i+1:]: F(1)})


N, L, B, W = (var(i) for i in range(4))
# Indices 4 + 5*i + (0..4) represent y, theta, yy, ytheta, thetatheta.
nu, lam, q, w = [[var(4+5*i+j) for j in range(5)] for i in range(4)]


def derivative(a, coordinate):
    if coordinate < 2:
        return Poly()
    d = coordinate - 2
    out = Poly()
    for m, c in poly(a).items():
        for i, k in enumerate(m):
            if k == 0:
                continue
            if i < 4:
                factor = var(4+5*i+d)
                if i != 3:
                    factor *= var(i)
            else:
                field, jet = divmod(i-4, 5)
                if jet > 1:
                    raise ArithmeticError("third derivative")
                factor = var(4+5*field+2+jet+d)
            out += Poly({m: c*k}) * (var(i)**(-1)) * factor
    return out


I = range(4)
A = range(2)
half = F(1, 2)
g = [[-N**2+L**2*W**2, -L**2*W, 0, 0],
     [-L**2*W, L**2, 0, 0],
     [0, 0, B**2, 0], [0, 0, 0, B**2]]
inv = [[-N**-2, -W*N**-2, 0, 0],
       [-W*N**-2, L**-2-W**2*N**-2, 0, 0],
       [0, 0, B**-2, 0], [0, 0, 0, B**-2]]
for i in I:
    for j in I:
        if sum(g[i][k]*inv[k][j] for k in I) != poly(i==j):
            raise AssertionError("metric inverse")

dg = [[[derivative(g[i][j], k) for k in I] for j in I] for i in I]
G = [[[half * sum(inv[k][a]*(dg[a][j][i]+dg[i][a][j]-dg[i][j][a])
                  for a in I) for j in I] for i in I] for k in I]


def ricci(i, j):
    return sum(derivative(G[k][i][j], k) - derivative(G[k][i][k], j)
               + sum(G[k][i][j]*G[l][k][l] - G[l][i][k]*G[k][j][l]
                     for l in I) for k in I)


R = [[ricci(i, j) for j in I] for i in I]
M = [[sum(inv[i][k]*R[k][j] for k in I) for j in I] for i in I]
h = [nu[i]+lam[i] for i in range(5)]
Z = L**2*N**-2


def dot(a, b):
    return a[0]*b[0] + a[1]*b[1]


def lap(a):
    return a[2]+a[4]


def check(label, expression):
    if expression:
        raise AssertionError((label, expression))


for i in A:
    for j in A:
        check("mixed", R[i][2+j])
        check("mixed transposed", R[2+j][i])
        expected = (-(lap(q)+dot(q, h))*int(i==j)-h[2+i+j]
                    +q[i]*h[j]+q[j]*h[i]-nu[i]*nu[j]-lam[i]*lam[j]
                    +half*Z*w[i]*w[j])
        check("meridional", R[2+i][2+j]-expected)
check("sigma", B**2*(M[0][0]+M[1][1])+lap(h)+dot(h, h))
check("nu", B**2*(M[0][0]+W*M[0][1])+lap(nu)+dot(h,nu)-half*Z*dot(w,w))
check("W", 2*B**2*M[0][1]+Z*(lap(w)+3*dot(h,w)-4*dot(nu,w)))
check("q+nu", R[2][2]+R[3][3]-B**2*(M[0][0]+M[1][1])
      +2*B**2*(M[0][0]+W*M[0][1])
      +2*lap(q)+2*lap(nu)+2*dot(nu,nu)-F(3,2)*Z*dot(w,w))
print("Passed exact Laurent polynomial identities for the metric inverse and Ricci tensor.")


# Independent strip reduction. Work at a single interior point.
# a=coth(y), c=csch(y), d=cot(theta). The relation a²=1+c²
# is used only in subtracting the background, as is d'=-1-d².
a, c, d = (var(i) for i in range(3))
bjet, ujet, sjet, wjet = nu, lam, q, w
ell0 = [a, d, -c**2, poly(0), -1-d**2]
nu0 = [c, poly(0), -a*c, poly(0), poly(0)]


def addjets(f, k):
    return [x+y for x, y in zip(f, k)]


ell = addjets(ell0, bjet)
lapse = addjets(nu0, ujet)
hs = addjets([a, poly(0), -c**2, poly(0), poly(0)], sjet)
check("sigma background", lap(ell0)+dot(ell0, ell0)-(a**2-c**2-1))
check("sigma reduction", lap(ell)+dot(ell, ell)-lap(ell0)-dot(ell0, ell0)
      -lap(bjet)-2*dot(ell0, bjet)-dot(bjet, bjet))
check("lapse reduction", lap(lapse)+dot(ell, lapse)
      -lap(ujet)-dot(ell0, ujet)-dot(bjet, lapse))
check("shift reduction", lap(wjet)+3*dot(ell, wjet)-4*dot(lapse, wjet)
      -(lap(wjet)+3*dot(ell0, wjet)-4*c*wjet[0])
      -3*dot(bjet, wjet)+4*dot(ujet, wjet))
check("s reduction", lap(hs)+dot(lapse, lapse)-lap(sjet)
      -2*c*ujet[0]-dot(ujet, ujet))


def residual(i, j):
    return (-ell[2+i+j]-ell[i]*ell[j]+hs[i]*ell[j]+hs[j]*ell[i]
            -2*lapse[i]*lapse[j])


def regular_part(i, j):
    return (-bjet[2+i+j]-bjet[i]*bjet[j]+sjet[i]*bjet[j]+sjet[j]*bjet[i]
            -2*ujet[i]*ujet[j])


check("diagonal constraint poles",
      half*(residual(0, 0)-residual(1, 1)-regular_part(0, 0)+regular_part(1, 1))
      -a*sjet[0]+2*c*ujet[0]-d*(bjet[1]-sjet[1])-half*(a**2-c**2-1))
check("mixed constraint poles", residual(0, 1)-regular_part(0, 1)
      -d*(sjet[0]-bjet[0])-a*sjet[1]+2*c*ujet[1])
print("Passed strip reduction and trace-free constraint checks.")

# t=tanh(y/2), dt/dy=(1-t²)/2. H=sinh(y)³/t⁴, psi=(1-t²)³.
# Multiply by (1-t²)³ to avoid inverting a polynomial.
t = var(0)
psi = (1-t**2)**3
psi_y = -3*t*(1-t**2)**3
check("rotation flux", 8*t**-1*psi_y + 24*(1-t**2)**3)
check("double zero", 1-psi - t**2*(3-3*t**2+t**4))

# The cleared inner lower bound decreases for x >= 0. The outer
# lower bound increases. Evaluate both at the worst endpoint.
def require(condition, message):
    if not condition:
        raise AssertionError(message)


inner = F(49, 100)**2/2 - F(23, 20)*F(3, 50) - F(3, 50)*F(3, 50)**2
outer = -F(23, 20)/18 - F(3, 50)
require(inner > 0 and outer > -F(1, 5), "trapping")
for a0 in [0, F(3, 20)]:
    for error in [-F(1, 20), F(1, 20)]:
        kinetic = F(3, 4)+a0-error-F(13, 20)**2/2
        require(F(2, 5) < kinetic < F(4, 5), "phase volume")
m0 = F(3, 20)
err = F(1, 50)
minimum = (m0-err)/(1+err+m0-err)
require(minimum > F(1, 10), "Komar tolerance")
require(m0/(1+m0) == F(3, 23), "Komar limit")
print("Passed horizon rotation, trapping and mass checks.")
print("Worst fraction within the stated error box:", minimum)
print("Scope: algebraic identities and inequalities only.")
