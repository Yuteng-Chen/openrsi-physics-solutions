"""Independent, deterministic checks of ellipsoids.md. Python 3.10+, standard library.

The dynamical comparison traces ordinary Cartesian billiards, recovers the
confocal coordinates independently after multiple wall hits, and tests linear
evolution in the proposed physical torus coordinates. There is no numerical
integration of the asserted equations of motion in this comparison.

All tests are auxiliary. No finite test establishes the large-time theorem.
"""
from fractions import Fraction as Q
from math import acos, asin, atan2, cos, dist, fsum, pi, prod, remainder, sin, sqrt


def require(test, name):
    if not test:
        raise AssertionError(name)


def omitted(xs, j):
    return [x for i, x in enumerate(xs) if i != j]


def exact_checks():
    """Exact rational test of inverse coordinates, metric and separation."""
    count = 0
    for n in range(1, 6):
        a = [Q(2*i+3) for i in range(n)]
        lam = [t-Q(3, 4) for t in a]
        low = [Q(0)] + [t-Q(7, 5) for t in a[1:]]
        for mask in range(1 << n):
            if n == 1 and mask == 0:
                continue
            high = [t-(Q(1, 5) if mask & (1 << i) else Q(0))
                    for i, t in enumerate(a)]

            def F(t):
                return prod(v-t for v in high+low[1:])

            def A(t):
                return prod(v-t for v in a)

            ai = [prod(x-u for u in omitted(a, i)) for i, x in enumerate(a)]
            v = [prod(u-x for u in omitted(lam, i)) for i, x in enumerate(lam)]
            r2 = [prod(x-t for t in lam)/k for x, k in zip(a, ai)]
            m2 = [-F(x)/(k*k) for x, k in zip(a, ai)]
            require(min(r2) > 0 and min(m2) >= 0, "exact positivity")
            for j, s in enumerate(lam):
                require(sum(b/(x-s) for b, x in zip(r2, a)) == 1, "confocal inverse")
                for k, t in enumerate(lam):
                    metric = sum(b/((x-s)*(x-t)) for b, x in zip(r2, a))
                    require(metric == (v[j]/A(s) if j == k else 0), "metric")
                interpolation = sum(t**j/prod(t-u for u in omitted(lam, k))
                                    for k, t in enumerate(lam))
                require(interpolation == int(j == n-1), "Lagrange interpolation")
            radial = sum(F(t)/(A(t)*k) for t, k in zip(lam, v))
            angular = sum(m/r for m, r in zip(m2, r2))
            require(radial+angular == 1, "Hamiltonian identity")
            for x, r, k in zip(a, r2, ai):
                p = sum(1/((x-t)*prod(t-u for u in omitted(lam, j)))
                        for j, t in enumerate(lam))
                require(k*p == 1/r, "azimuth interpolation")
            count += 1
    print(f"PASS {count} exact rational separation and interpolation cases")


def quadrature(n=64):
    """Generate an even-order Gauss-Legendre rule on [0,1] by Newton iteration."""
    nodes = []
    for i in range(n//2):
        x = cos(pi*(i+0.75)/(n+0.5))
        for _ in range(18):
            a, b = 1.0, x
            for k in range(2, n+1):
                a, b = b, ((2*k-1)*x*b-(k-1)*a)/k
            derivative = n*(a-x*b)/(1-x*x)
            step = b/derivative
            if abs(step) < 1e-15:
                break
            x -= step
        require(abs(step) < 1e-15, "quadrature nodes")
        w = 1/((1-x*x)*derivative**2)
        nodes.extend([((1+x)/2, w), ((1-x)/2, w)])
    require(abs(fsum(w for _, w in nodes)-1) < 1e-13, "quadrature weight sum")
    return nodes


RULE = quadrature()


def solve(matrix, b):
    rows = [list(row)+[rhs] for row, rhs in zip(matrix, b)]
    n = len(b)
    for i in range(n):
        pivot = max(range(i, n), key=lambda j: abs(rows[j][i]))
        rows[i], rows[pivot] = rows[pivot], rows[i]
        d = rows[i][i]
        require(abs(d) > 1e-16, "nonsingular moments")
        rows[i] = [x/d for x in rows[i]]
        for j in range(n):
            if j != i:
                d = rows[j][i]
                rows[j] = [t-d*x for t, x in zip(rows[j], rows[i])]
    return [row[-1] for row in rows]


def dot(a, b):
    return fsum(x*y for x, y in zip(a, b))


def trace(x, v, weights, t):
    """Cartesian free flight. Direct line intersection and orthogonal reflection."""
    hits = 0
    while True:
        a = fsum(k*u*u for u, k in zip(v, weights))
        b = fsum(k*u*y for u, y, k in zip(v, x, weights))
        c = fsum(k*y*y for y, k in zip(x, weights))-1
        tau = (-b+sqrt(b*b-a*c))/a
        require(tau > 0 and hits < 1000, "positive free flight")
        step = min(t, tau)
        x = [y+step*u for y, u in zip(x, v)]
        if t <= tau:
            return x, v, hits
        normal = [k*y for k, y in zip(weights, x)]
        factor = 2*dot(v, normal)/dot(normal, normal)
        v = [u-factor*y for u, y in zip(v, normal)]
        t -= tau
        hits += 1


class Torus:
    def __init__(self, a, p, R=None, centers=None, widths=None):
        self.n = n = len(a)
        self.a, self.p = a, p
        self.R = R = (a[0] if p[0] == 1 else 0.79*a[0]) if R is None else R
        self.r = sqrt(R)
        self.angles = [i for i, b in enumerate(p) if b == 2]
        self.reps = [3-x for x in p]
        self.sign = [(-1)**(n-j-1) for j in range(n)]
        self.ai = [prod(t-u for u in omitted(a, j)) for j, t in enumerate(a)]
        self.weights = [1/x for x, copies in zip(a, p) for _ in range(copies)]
        self.d = d = [None]
        self.h = h = [None]
        for j in range(1, n):
            gap = a[j]-a[j-1]
            h.append((0.27 if p[j] == 1 else 0.22)*gap if widths is None else widths[j-1])
            default = a[j]-h[j] if p[j] == 1 else a[j]-0.41*gap
            d.append(default if centers is None else centers[j-1])
        self.m = {i: sqrt(-self.F(a[i]))/abs(self.ai[i]) for i in self.angles}
        self.legs = [self.leg(j, 1) for j in range(n)]
        columns = [[2*e*x for x in leg] for e, leg in zip(self.reps, self.legs)]
        rows = list(zip(*columns))
        self.M = rows[:n]
        self.N = [[self.m[i]*self.ai[i]*x for x in row]
                  for i, row in zip(self.angles, rows[n:])]
        self.beta = solve(self.M, [0]*(n-1)+[1])
        self.omega = [2*pi*b for b in self.beta]+[dot(row, self.beta) for row in self.N]

    def F(self, t):
        return (self.R-t)*prod((d-t)**2-h*h for d, h in zip(self.d[1:], self.h[1:]))

    def leg(self, j, fraction):
        """Integrate all signed primitives up to a point on the increasing leg."""
        values = []
        for node, w in RULE:
            s = fraction*node
            if j == 0:
                t = self.R-(self.r*(1-s))**2
                factor = self.r
            else:
                t = self.d[j]-self.h[j]*cos(pi*s)
                factor = pi/(2*sqrt(t-self.R))
            for k in range(1, self.n):
                if k != j:
                    factor /= sqrt((t-self.d[k])**2-self.h[k]**2)
            data = [t**k for k in range(self.n)]+[1/(self.a[i]-t) for i in self.angles]
            values.append([self.sign[j]*w*fraction*factor*y for y in data])
        return [fsum(row) for row in zip(*values)]

    def initial(self):
        """Start in the interior of every leg. Compute Cartesian velocity once."""
        lam = [0.43*self.R]+[d+0.18*h for d, h in zip(self.d[1:], self.h[1:])]
        rates = [(-1)**j*2*sqrt(self.F(t))/prod(abs(t-u) for u in omitted(lam, j))
                 for j, t in enumerate(lam)]
        x, v = [], []
        for i, a in enumerate(self.a):
            r = sqrt(prod(a-t for t in lam)/self.ai[i])
            dr = -r*sum(k/(a-t) for t, k in zip(lam, rates))/2
            if self.p[i] == 1:
                x.append(r)
                v.append(dr)
            else:
                x.extend([r, 0.0])
                v.extend([dr, self.m[i]/r])
        require(abs(dot(v, v)-1) < 1e-11, "unit speed")
        return x, v

    def phases(self, x, v):
        """Invert only the Cartesian state, with no stored leg itinerary or impact count."""
        radii, rv, angles, negative = [], [], [], []
        start = 0
        for p in self.p:
            X, V = x[start:start+p], v[start:start+p]
            radii.append(dot(X, X))
            rv.append(dot(X, V))
            negative.append(p == 1 and X[0] < 0)
            if p == 2:
                angles.append(atan2(X[1], X[0]))
            start += p
        columns = []
        for j in range(self.n):
            lo = self.a[j-1] if j else 0
            hi = self.a[j]
            for _ in range(72):
                t = (lo+hi)/2
                if t == lo or t == hi:
                    break
                value = fsum(b/(a-t) for a, b in zip(self.a, radii))
                if value < 1:
                    lo = t
                else:
                    hi = t
            t = (lo+hi)/2
            # Differentiate the confocal equation to obtain the leg orientation.
            descending = fsum(b/(a-t) for a, b in zip(self.a, rv)) > 0
            if j == 0:
                s = 1-sqrt(max(0, (self.R-t)/self.R))
            else:
                y = (self.d[j]-t)/self.h[j]
                require(abs(y) < 1+1e-8, "point outside caustic interval")
                s = acos(min(1, max(-1, y)))/pi
            values = self.leg(j, s)
            if descending:
                values = [2*l-z for l, z in zip(self.legs[j], values)]
            # The sign changes at the upper endpoint. The first round trip
            # ascends on the positive sheet and descends on the negative one.
            if self.p[j] == 1 and negative[j] != descending:
                values = [2*l+z for l, z in zip(self.legs[j], values)]
            columns.append(values)
        data = [fsum(row) for row in zip(*columns)]
        w = solve(self.M, data[:self.n])
        out = [2*pi*x for x in w]
        for i, theta, val, row in zip(self.angles, angles, data[self.n:], self.N):
            out.append(theta-self.m[i]*self.ai[i]*val+dot(row, w))
        return out

    def comparison(self):
        x, v = self.initial()
        start = self.phases(x, v)
        err = []
        hits = 0
        for t in (0.093, 0.8, 1.587, 2.29, 3.81, 6.17, 12.01, 19.7, 31.92, 58.3):
            y, u, hits = trace(x, v, self.weights, t)
            phases = self.phases(y, u)
            err.extend(abs(remainder(b-a-t*f, 2*pi))
                       for a, b, f in zip(start, phases, self.omega))
        require(max(err) < 2e-7, "physical torus phase mismatch")
        return hits, max(err)


def check_dynamics():
    values = []
    for p in ((2,), (1, 1), (1, 2), (2, 1), (2, 2), (1, 1, 1), (2, 1, 2),
              (1, 2, 1), (2, 2, 2), (1, 2, 1, 2), (2, 1, 2, 1), (1, 1, 1, 1, 1)):
        a = (1.39, 2.48, 4.61, 6.89, 9.41)[:len(p)]
        values.append(Torus(a, p).comparison())
    print(f"PASS {10*len(values)} direct Cartesian states in {len(values)} block types, "
          f"up to {max(x[0] for x in values)} reflections")
    print(f"     maximum error in linearized torus angles {max(x[1] for x in values):.3e} rad")


def check_limits():
    errors = []
    for p in ((1, 1, 1), (2, 1, 2), (1, 2, 1, 2), (2, 2, 2, 2)):
        a = (1.39, 2.48, 4.61, 6.89)[:len(p)]
        obj = Torus(a, p, widths=[0]*(len(p)-1))
        r = obj.r
        expected = [pi/(obj.reps[0]*r)]
        expected.extend(2*asin(r/sqrt(obj.d[j]))/(obj.reps[j]*r)
                        for j in range(1, obj.n))
        expected.extend(asin(r/sqrt(a[i]))/r for i in obj.angles)
        errors.append(dist(obj.omega, expected))
    require(max(errors) < 1e-9, "simultaneous collapse formula")
    print(f"PASS {len(errors)} simultaneous interval limits, maximum error {max(errors):.3e}")


def check_variations():
    a = [1.12, 2.74, 4.58, 6.92]
    R, r = a[0], sqrt(a[0])
    # First derivative along an admissible singleton endpoint.
    p = (1, 2, 1, 2)
    f0 = Torus(a, p, widths=[0, 0, 0]).omega
    expected = [0.0]*len(f0)
    expected[2] = 1/(2*a[2]*sqrt(a[2]-R))
    h = 0.0003
    f1 = Torus(a, p, widths=[0, h, 0]).omega
    f2 = Torus(a, p, widths=[0, 2*h, 0]).omega
    derivative = [(-3*x+4*y-z)/(2*h) for x, y, z in zip(f0, f1, f2)]
    error = dist(derivative, expected)
    require(error < 1e-7, "singleton first derivative")
    print(f"PASS moving singleton endpoint, derivative error {error:.3e}")

    # Second derivatives from the full moment matrix, not the two-column formulas.
    # Moving the middle interval tests poles on both sides of its center.
    errors = []
    p = (1, 2, 2, 2)
    for j in range(1, 4):
        def numerators(h):
            widths = [0, 0, 0]
            widths[j-1] = h
            w = Torus(a, p, widths=widths).omega
            L = pi/(2*w[0])
            return [L]+[L*x for x in w[4:]]
        f0 = numerators(0)
        h = 0.015
        f1, f2 = numerators(h), numerators(h/2)
        actual = [(16*y-x-15*z)/(3*h*h) for z, x, y in zip(f0, f1, f2)]
        d = Torus(a, p, widths=[0, 0, 0]).d[j]
        l2 = r/(4*(d-R)*d)
        expected = [l2]+[sqrt(x-R)*l2/(x-d) for x in a[1:]]
        errors.append(dist(actual, expected))
    require(max(errors) < 2e-7, "physical second-order variation")
    print(f"PASS {len(errors)} quadratic variations with azimuths, maximum error "
          f"{max(errors):.3e}")


def check_launch_inverse():
    """Recover F from initial Cartesian data, including transverse orientations."""
    errors = []
    for full in ((3,), (1, 1), (1, 3, 1), (4, 1, 3), (1, 5, 3, 1), (1, 1, 1, 1)):
        a = (1.39, 2.48, 4.61, 6.89)[:len(full)]
        orbit = Torus(a, [min(2, n) for n in full])
        x, v = orbit.initial()
        radii, rv, cross = [], [], []
        start = 0
        for p in full:
            # Embed the reduced plane into a block of the actual dimension.
            X, V = [x[start]]+[0]*(p-1), [v[start]]
            if p > 1:
                direction = [cos(j+1.8) for j in range(p-1)]
                orientation = [b/sqrt(dot(direction, direction)) for b in direction]
                V.extend([v[start+1]*b for b in orientation])
                recovered = [b/sqrt(dot(V[1:], V[1:])) for b in V[1:]]
                errors.append(dist(orientation, recovered))
            start += min(2, p)
            radii.append(dot(X, X))
            rv.append(dot(X, V))
            cross.append(dot(X, X)*dot(V, V)-dot(X, V)**2)

        roots = []
        for j in range(len(a)):
            lo, hi = (a[j-1] if j else 0), a[j]
            for _ in range(64):
                t = (lo+hi)/2
                if t == lo or t == hi:
                    break
                if fsum(r/(b-t) for r, b in zip(radii, a)) < 1:
                    lo = t
                else:
                    hi = t
            roots.append((lo+hi)/2)
        samples = [-k*k*c for k, c in zip(orbit.ai, cross)]
        for j, t in enumerate(roots):
            d = prod(abs(t-z) for z in omitted(roots, j))
            num = -2*fsum(z/(b-t) for z, b in zip(rv, a))
            den = fsum(r/(b-t)**2 for r, b in zip(radii, a))
            samples.append((d*num/den)**2/4)
        points = list(a)+roots
        for t in [0.0, 0.35, a[-1]*0.8, *orbit.d[1:]]:
            recovered = fsum(value*prod((t-r)/(s-r) for r in omitted(points, i))
                             for i, (s, value) in enumerate(zip(points, samples)))
            errors.append(abs(recovered-orbit.F(t))/(1+abs(orbit.F(t))))
    require(max(errors) < 1e-9, "launch parameter reconstruction")
    print(f"PASS launch inverse for six original multiplicity patterns, maximum scaled "
          f"error {max(errors):.3e}")


if __name__ == "__main__":
    exact_checks()
    check_dynamics()
    check_limits()
    check_variations()
    check_launch_inverse()
    print("Auxiliary checks only. No official checker verdict is asserted.")
