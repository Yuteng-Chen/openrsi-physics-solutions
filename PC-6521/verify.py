"""Reproducible auxiliary checks for the two-semiaxis billiard proof.

Run with Python 3.10+ and the standard library. These checks do not prove
the asymptotic result. The full mathematical argument is in proof.md.
"""
from itertools import permutations
from math import acos, asin, atan, cos, dist, fsum, pi, sin, sqrt


def require(condition, label):
    if not condition:
        raise AssertionError(label)


class Poly(dict):
    """Sparse polynomials with integer coefficients and sorted variable tuples."""

    @staticmethod
    def cast(x):
        return x if isinstance(x, Poly) else Poly({(): x}) if x else Poly()

    def __add__(self, b):
        c = Poly(self)
        for k, n in self.cast(b).items():
            c[k] = c.get(k, 0) + n
            if not c[k]:
                del c[k]
        return c

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -n for k, n in self.items()})

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return (-self) + b

    def __mul__(self, b):
        c = Poly()
        for i, a in self.items():
            for j, n in self.cast(b).items():
                k = tuple(sorted(i + j))
                c[k] = c.get(k, 0) + a*n
                if not c[k]:
                    del c[k]
        return c

    __rmul__ = __mul__

    def __pow__(self, n):
        require(isinstance(n, int) and n >= 0, "bad polynomial exponent")
        p = self.cast(1)
        for _ in range(n):
            p = p * self
        return p


def polynomial_checks():
    R, S, u, v, w, c, A, D, U = (Poly({(s,): 1}) for s in "RSuvwcADU")
    m2 = u*v*w
    ell2 = (1+u)*(1-v)*(1-w)
    lam = 1+u-v-w
    x2 = D*D - A*A - U
    y2 = 1-x2
    B = U+1
    # For the focal return use s = U/(D+A), clearing all denominators.
    equations = {
        "metric": (1+R)*S + R*(1-S) - (R+S),
        "psi separation": (1+R) - (1-S) - (R+S),
        "radial": ((R-lam)*R*(R+1) - m2*(R+1) + ell2*R
                   - (R-u)*(R+v)*(R+w)),
        "polar": ((S+lam)*S*(1-S) - m2*(1-S) - ell2*S
                  - (u+S)*(S-v)*(w-S)),
        "focal wall equation": (U+x2)*U*U+2*U*A*U*(D+A)-U*U*(D+A)**2,
        "focal velocity normal product": B*x2+(D+A)*A+U*y2-D*(D+A),
        "squared normal": (B*B*x2+(D+A)**2+2*U*A*(D+A)+U*U*y2
                           - B*((D+A)**2+x2)),
        "focal return duration": (2*D*(D+A)-U) - ((D+A)**2+x2),
        "focal rotation norm": (B-2*D*D)**2+4*D*D*(B-D*D)-B**2,
        "second order integral primitive": (2*c-(R+c))-(c-R),
    }
    for label, p in equations.items():
        require(p == {}, label)
    for n in (2, 3):
        xs = [R, S, u][:n]
        determinant = Poly()
        product = Poly.cast(1)
        for i in range(n):
            for j in range(i+1, n):
                product *= xs[j] - xs[i]
        for perm in permutations(range(n)):
            term = Poly.cast(1)
            for i in range(n):
                term *= xs[perm[i]]**i
                for j in range(i+1, n):
                    if perm[i] > perm[j]:
                        term = -term
            determinant += term
        require(determinant == product, "Vandermonde factorization")
    print("PASS exact polynomial checks for separation and focal reflection")
    print("PASS exact Vandermonde factorization, orders 2 and 3")


def dot(x, y):
    return fsum(a*b for a, b in zip(x, y))


def advance(x, v, dt):
    return tuple(a+dt*b for a, b in zip(x, v))


def straight_billiard(x, velocity, weights, duration):
    """Euclidean free flight with quadratic wall intersections and specular reflection."""
    impacts = 0
    while True:
        v = velocity
        a = fsum(k*t*t for k, t in zip(weights, v))
        b = fsum(k*t*s for k, t, s in zip(weights, v, x))
        c = fsum(k*t*t for k, t in zip(weights, x)) - 1
        dt = (-b+sqrt(b*b-a*c))/a
        require(dt > 0, "nonpositive free flight")
        if dt >= duration:
            return advance(x, v, duration), v, impacts
        x = advance(x, v, dt)
        duration -= dt
        normal = tuple(k*t for k, t in zip(weights, x))
        velocity = advance(v, normal, -2*dot(v, normal)/dot(normal, normal))
        impacts += 1
        require(impacts < 100, "unexpected collision count")


def block(n, rho, drho, angle, dangle):
    if n == 1:
        return (rho,), (drho,)
    a, b = cos(angle), sin(angle)
    return (rho*a, rho*b), (drho*a-rho*b*dangle, drho*b+rho*a*dangle)


class Orbit:
    def __init__(self, p, q, U, u, v, w):
        self.p, self.q = p, q
        self.U, self.u, self.v, self.w = U, u, v, w
        self.m = sqrt(u*v*w)
        self.ell = sqrt((1+u)*(1-v)*(1-w))
        self.r = sqrt(U-u)
        self.branch = 1

    def flow(self, z, y):
        """Use z as independent variable up to each wall, keeping elapsed time."""
        gamma, phi, psi, t = y
        R = self.u+z*z
        S = self.v+(self.w-self.v)*sin(gamma)**2
        dz = sqrt((R+self.v)*(R+self.w))
        dphi = self.m*(1/R+1/S) if self.p == 2 else 0.0
        dpsi = self.ell*(1/(1-S)-1/(1+R)) if self.q == 2 else 0.0
        return sqrt(self.u+S)/dz, dphi/dz, dpsi/dz, (R+S)/dz

    def cartesian(self, z, y):
        gamma, phi, psi, _ = y
        dg, dp, dq, dt = self.flow(z, y)
        R = self.u + z*z
        if self.v == 0 and self.w == 1:
            s, c = sin(gamma), cos(gamma)
            ds, dc = c*dg, -s*dg
        elif self.v == 0:
            s = sqrt(self.w)*sin(gamma)
            ds = sqrt(self.w)*cos(gamma)*dg
            c = sqrt(1-s*s)
            dc = -s*ds/c
        elif self.w == 1:
            c = sqrt(1-self.v)*cos(gamma)
            dc = -sqrt(1-self.v)*sin(gamma)*dg
            s = sqrt(1-c*c)
            ds = -c*dc/s
        else:
            s = sqrt(self.v+(self.w-self.v)*sin(gamma)**2)
            c = sqrt(1-s*s)
            ds = (self.w-self.v)*sin(gamma)*cos(gamma)*dg/s
            dc = -s*ds/c
        radius, dr = (self.branch*z, self.branch) if self.u == 0 else (sqrt(R), z/sqrt(R))
        x, dx = block(self.p, radius*s, dr*s+radius*ds, phi, dp)
        y, dy = block(self.q, sqrt(R+1)*c, z*c/sqrt(R+1)+sqrt(R+1)*dc, psi, dq)
        return x+y, tuple(t/dt for t in dx+dy)

    def propagate(self, z, end, y, steps):
        """Classical fourth-order Runge-Kutta on one smooth flight segment."""
        h = (end-z)/steps
        t0 = z
        for i in range(steps):
            z = t0+i*h
            k1 = self.flow(z, y)
            k2 = self.flow(z+h/2, advance(y, k1, h/2))
            k3 = self.flow(z+h/2, advance(y, k2, h/2))
            k4 = self.flow(z+h, advance(y, k3, h))
            y = tuple(a+h*(b+2*c+2*d+e)/6 for a, b, c, d, e in zip(y, k1, k2, k3, k4))
        return y

    def compare(self):
        weights = (1/self.U,)*self.p + (1/(self.U+1),)*self.q
        y = (4.13, 0.41, 1.86, 0.0)
        z = -0.73*self.r
        x0, d0 = self.cartesian(z, y)
        require(abs(dot(d0, d0)-1) < 1e-13, "initial unit speed")
        errors = []
        for collision in range(7):
            for f in (-0.61, -0.09, 0.22, 0.73, 1.0):
                end = self.r*f
                y = self.propagate(z, end, y, 384)
                z = end
                if f == 1.0:
                    # Fold the signed radial cycle by reversing its orientation.
                    if self.u == 0:
                        self.branch *= -1
                    z = -self.r
                    continue
                x, d = self.cartesian(z, y)
                require(abs(dot(d, d)-1) < 1e-13, "unit speed")
                direct, dv, count = straight_billiard(x0, d0, weights, y[-1])
                require(count == collision, "mismatched collision counts")
                errors.append(max(dist(direct, x), dist(dv, d)))
        require(max(errors) < 1e-8, "separated equations disagree with direct billiards")
        print(f"PASS blocks ({self.p},{self.q}), u={self.u}, {len(errors)} states, "
              f"maximum distance {max(errors):.3e}")

    def frequencies(self):
        def integrate(f, a, b, n=2048):
            # Composite Simpson rule.
            h = (b-a)/n
            return h*(f(a)+f(b)+fsum((2+2*(k % 2))*f(a+h*k) for k in range(1,n)))/3

        def radial(f):
            return 2*integrate(lambda z: f(self.u+z*z)/sqrt(
                (self.u+self.v+z*z)*(self.u+self.w+z*z)), 0, self.r)

        def polar(f):
            def integrand(g):
                S = self.v+(self.w-self.v)*sin(g)**2
                return f(S)/sqrt(self.u+S)
            return integrate(integrand, 0, pi if 0 < self.v < self.w < 1 else 2*pi)

        t1, t2 = radial(lambda x: 1), polar(lambda x: 1)
        D = radial(lambda x:x)/t1 + polar(lambda x:x)/t2
        data = [(pi if self.u == 0 else 2*pi)/t1/D, 2*pi/t2/D]
        if self.p == 2:
            data.append(self.m*(radial(lambda x:1/x)/t1+polar(lambda x:1/x)/t2)/D)
        if self.q == 2:
            data.append(self.ell*(polar(lambda x:1/(1-x))/t2-radial(lambda x:1/(1+x))/t1)/D)
        return data


def check_limiting_frequencies():
    errors = []
    delta = 1e-8
    c = 0.37
    for U, u in [(1.7, 0.35), (4.0, 1.12), (0.85, 0.27)]:
        r = sqrt(U-u)
        def a(j):
            return asin(r/sqrt(U+j))/r
        for p, q, v, w, expected in [
                (2, 2, c-delta, c+delta, (pi/r, 2*a(c), a(0), a(1))),
                (1, 2, 0, delta, (pi/r, a(0), a(1))),
                (2, 1, 1-delta, 1, (pi/r, a(1), a(0)))]:
            actual = Orbit(p, q, U, u, v, w).frequencies()
            errors.append(dist(actual, expected))
    require(max(errors) < 1e-6, "limiting frequencies")
    print(f"PASS {len(errors)} near-limit frequency vectors at offset 1e-8, "
          f"maximum distance {max(errors):.3e}")


def check_second_order():
    # Recover L and V separately from the two numerical frequencies.
    errors = []
    for U in (0.3, 1.7, 4.0):
        r = sqrt(U)
        for c in (0.21, 0.43, 0.72):
            def coefficients(h):
                a, _, b = Orbit(1, 2, U, 0, c-h, c+h).frequencies()
                L = pi/(2*a)
                return (L-r)/h**2, (L*b-atan(r))/h**2
            # Richardson extrapolation in h^2.
            h = 0.002
            actual = [(4*x-y)/3 for x, y in zip(coefficients(h/2), coefficients(h))]
            l2 = r/(4*c*(U+c))
            expected = l2, l2/(1-c)
            errors.append(max(abs(a/b-1) for a, b in zip(actual, expected)))
    require(max(errors) < 2e-7, "focal disk quadratic coefficients")
    print(f"PASS {len(errors)} focal-disk expansions, maximum relative coefficient error "
          f"{max(errors):.3e}")


def check_focal_return():
    errors = []
    x0 = (0, 1, 0)
    for U in (0.21, 1.7, 4.0):
        B = U+1
        weights = (1/U, 1/B, 1/B)
        for ell in (-1, -0.85, -0.2, 0, 0.31, 0.99, 1):
            delta = 2*acos(ell/sqrt(B))
            T = 2*sqrt(B-ell**2)
            target = (0, cos(delta), sin(delta))
            for angle in (0, pi/2, -0.24, 2.41, 4.2):
                a = sqrt(1-ell**2)
                d = (a*sin(angle), a*cos(angle), ell)
                x1, d1, count = straight_billiard(x0, d, weights, T)
                angular_momentum = x1[1]*d1[2]-x1[2]*d1[1]
                reverse = tuple(-y for y in d1)
                x2, d2, count2 = straight_billiard(x1, reverse, weights, T)
                require(count == count2 == 1, "focal return bounce count")
                errors.append(max(dist(target, x1), dist(x0, x2),
                                  dist(d, tuple(-y for y in d2)),
                                  abs(ell-angular_momentum)))
    require(max(errors) < 1e-10, "focal one-bounce map or its inverse")
    print(f"PASS {len(errors)} focal returns and reversals, maximum error {max(errors):.3e}")


if __name__ == "__main__":
    polynomial_checks()
    for p, q, v, w in [(2, 2, 0.2, 0.7), (1, 2, 0.0, 0.64), (2, 1, 0.09, 1.0)]:
        Orbit(p, q, 1.7, 0.35, v, w).compare()
    Orbit(1, 2, 1.7, 0, 0.25, 0.73).compare()
    Orbit(1, 1, 1.7, 0, 0.25, 1).compare()
    Orbit(1, 1, 1.7, 0.35, 0, 1).compare()
    check_limiting_frequencies()
    check_second_order()
    check_focal_return()
    print("All auxiliary checks passed. No official checker result is asserted.")
