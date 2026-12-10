"""Independent finite tests for The reflection complexity of symplectic jets.
Python 3, standard library. Coefficients and matrix entries use exact arithmetic.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, prod
from random import Random


class Series:
    """One-variable rational Taylor polynomial, truncated to the active order."""
    order = 1

    def __init__(self, data=0):
        values = list(data) if isinstance(data, (list, tuple)) else [data]
        self.a = [F(x) for x in (values + [0] * (self.order + 1))[:self.order + 1]]

    @classmethod
    def coerce(cls, value):
        return value if isinstance(value, cls) else cls(value)

    def __add__(self, other):
        other = self.coerce(other)
        return Series([a + b for a, b in zip(self.a, other.a)])

    __radd__ = __add__

    def __neg__(self):
        return Series([-x for x in self.a])

    def __sub__(self, other):
        return self + (-self.coerce(other))

    def __rsub__(self, other):
        return self.coerce(other) - self

    def __mul__(self, other):
        if not isinstance(other, Series):
            return Series([a * other for a in self.a])
        return Series([sum(self.a[i] * other.a[n-i] for i in range(n+1))
                       for n in range(self.order+1)])

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.coerce(other)
        out = []
        for n in range(self.order+1):
            rest = sum(out[i] * other.a[n-i] for i in range(n))
            out.append((self.a[n] - rest) / other.a[0])
        return Series(out)

    def sqrt_one(self):
        assert self.a[0] == 1
        out = [F(1)]
        for n in range(1, self.order+1):
            out.append((self.a[n] - sum(out[i]*out[n-i] for i in range(1,n))) / 2)
        return Series(out)


def evaluate(coefficients, x):
    result = Series()
    for coefficient in reversed(coefficients):
        result = result * x + coefficient
    return result


def reflected_ray(normal, graph, q, p):
    """Trace the graph intersection and the normalized specular direction directly."""
    nx, nz = normal
    w = (1 - p*p).sqrt_one()
    tau = Series()
    for degree in range(1, Series.order+1):
        x, z = q + tau*p, tau*w
        a = nz*x - nx*z
        residual = nx*x + nz*z - evaluate(graph, a)
        tau.a[degree] -= residual.a[degree] / nz
    x, z = q + tau*p, tau*w
    a = nz*x - nx*z
    assert not any((nx*x + nz*z - evaluate(graph,a)).a)
    grad = evaluate([i*graph[i] for i in range(1,len(graph))], a)
    gx, gz = nx - nz*grad, nz + nx*grad
    b = 2*(p*gx + w*gz)/(gx*gx + gz*gz)
    dx, dz = p - b*gx, w - b*gz
    # Transport the output frame through the *tangent plane*, then find the intercept.
    def frame(u, v):
        ncoef = 2*(nx*u + nz*v)
        return u - ncoef*nx, v - ncoef*nz
    x, z = frame(x,z)
    dx, dz = frame(dx,dz)
    return x - z*dx/dz, dx


def oblique_graphs():
    count = 0
    for s in range(2,8):
        Series.order = s-1
        for nx, nz in [(F(0),F(1)), (F(3,5),F(4,5)), (F(5,13),F(-12,13))]:
            for q1,p1 in [(F(2,3),F(-1,4)), (F(-3,4),F(2,5)), (F(0),F(1,2))]:
                q = Series([0,q1,F(1,7),F(-2,9)])
                p = Series([0,p1,F(-1,5),F(3,11)])
                graph = [F(0),F(0),F(2,3),F(-1,5),F(1,8)] + [F(0)]*3
                new_graph = graph.copy()
                change = F(-4,7)
                new_graph[s] += change
                Q0,P0 = reflected_ray((nx,nz),graph,q,p)
                Q1,P1 = reflected_ray((nx,nz),new_graph,q,p)
                assert Q1.a == Q0.a
                expected = [F(0)]*s
                expected[-1] = 2*nz*change*s*q1**(s-1)/nz**s
                assert (P1-P0).a == expected
                count += 1
    return count


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def matmul(a,b):
    cols = list(zip(*b))
    return [[sum(x*y for x,y in zip(row,col)) for col in cols] for row in a]


def shear(side, sym):
    d = len(sym)
    result = eye(2*d)
    for i,j in product(range(d), repeat=2):
        if side == "U":
            result[i][d+j] = sym[i][j]
        else:
            result[d+i][j] = sym[i][j]
    return result


def nested_transfers():
    rng = Random(39)
    words = 0
    for d in range(1,5):
        ident = eye(d)
        neg = [[-x for x in row] for row in ident]
        U = shear("U",ident)
        Jword = [U,shear("V",neg),U]
        for trial in range(20):
            intended = U
            actual = U
            flights = 1
            for slot in range(5):
                raw = [[rng.randrange(-3,4) for _ in range(d)] for _ in range(d)]
                sym = [[raw[i][j]+raw[j][i] for j in range(d)] for i in range(d)]
                side = "U" if (slot+trial)%2 else "V"
                intended = matmul(intended,shear(side,sym))
                if side == "U":
                    middle = shear("V",[[-v for v in row] for row in sym])
                    expanded = Jword + [middle] + Jword*3
                else:
                    expanded = Jword*4 + [shear("V",sym)]
                flights += sum(piece is U for piece in expanded)
                for piece in expanded:
                    actual = matmul(actual,piece)
            assert actual == intended
            assert flights == 41
            words += 1
    return words


def compositions(total,variables):
    if variables == 1:
        yield (total,)
    else:
        for i in range(total+1):
            for tail in compositions(total-i,variables-1):
                yield (i,)+tail


@lru_cache(maxsize=None)
def extractor(n,b,j):
    """Weight of sample j for extracting q^(n-b)*p^b by interpolation."""
    coeffs, denom = [1], 1
    for l in range(n+1):
        if l == j:
            continue
        nxt = [0]*(len(coeffs)+1)
        for h,val in enumerate(coeffs):
            nxt[h] -= l*val
            nxt[h+1] += val
        coeffs = nxt
        denom *= j-l
    return F(coeffs[b],denom*comb(n,b))


def simplex_interpolation():
    cases = 0
    for d, limit in [(1,9),(2,7),(3,6),(4,5)]:
        q = tuple(2*i-3 for i in range(d))
        p = tuple((-1)**i*(i+2) for i in range(d))
        for s in range(3,limit+1):
            for nu in compositions(s,d):
                points = list(product(*(range(n+1) for n in nu)))
                assert all(sum(t)<=s for t in points)
                sample = {t:prod((x+j*y)**n for x,y,j,n in zip(q,p,t,nu))
                          for t in points}
                for b in points:
                    total = sum(prod(extractor(n,u,j) for n,u,j in zip(nu,b,t))*sample[t]
                                for t in points)
                    target = prod(x**(n-u)*y**u for x,y,n,u in zip(q,p,nu,b))
                    assert total == target
                    cases += 1
    return cases


if __name__ == "__main__":
    print("Exact oblique reflection jet comparisons:", oblique_graphs())
    print("Exact 41-positive-flight matrix products (dimensions 1 to 4):", nested_transfers())
    print("Exact simplex interpolation monomial checks:", simplex_interpolation())
