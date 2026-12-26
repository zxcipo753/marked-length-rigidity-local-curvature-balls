#!/usr/bin/env python3
"""Rational certificates for the estimates in main.tex. Standard library only.

The radial calculation bounds entire closed intervals, including r=0.
The final three tests check individual algebraic examples.
This program does not verify the analytic or geometric arguments.
"""
from fractions import Fraction as F
from math import factorial, isqrt
from functools import lru_cache


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def loexp(x, n=60):
    """Lower bound for exp(x), x >= 0."""
    check(x >= 0, 'exponential argument')
    return sum(F(x**k, factorial(k)) for k in range(n+1))


def log_bounds(x, n=20):
    """Positive atanh series, with geometric majorant for its tail."""
    check(x >= 1, 'log argument')
    z = F(x-1, x+1)
    a = 2*sum(z**(2*j+1)/(2*j+1) for j in range(n))
    return a, a + 2*z**(2*n+1)/((2*n+1)*(1-z*z))


def geometry_scales():
    e = loexp(F(86, 10))
    u = F(9996, 10000)
    check((e-1)/(e+1) > u, 'tanh(4.3)')
    check(F(3, 2) < F(5, 4)**2, 'scale step')
    # tanh(10) > u and sqrt(3/2)*coth(10) < 5/4.
    check(F(3, 2) < (F(5, 4)*u)**2, 'horosphere upper bound and segment lower rate')
    check(F(4, 5)*u > F(79, 100), 'lower rate relative to local minimum')
    check(F(5, 4) / u < F(13, 10), 'upper rate relative to local minimum')
    check(2*F(79, 100) > F(13, 10), 'graph transform rates')
    # The tail is estimated on blocks of length 10/a_j.
    b = F(4, 5)
    tail = F(5, 4)/(2*b)/(1-F(5, 4)/loexp(20*b))
    check(tail < F(4, 5), 'tail integral')
    l2, h2 = log_bounds(2)
    lam = F(999, 1000)
    check(h2/u + 2*F(4, 5)/loexp(2*F(43, 10)*u) < l2/lam,
          'visual product from one right angle')
    r = F(1317, 1000)
    check(sum(r**(2*i)/factorial(2*i) for i in range(7)) > 2,
          'arcosh(2) radius')
    check(r < F(14, 10)*lam, 'first localization')
    check(F(3, 2)/lam**2 < 1+2*H, 'renormalized curvature width')
    d = F(1, 200)
    check(F(6, 5) <= F(3, 2)*(1-20*d)**2, 'pointwise curvature test')
    check(F(1, 1000)**2 <= d**2*F(99, 100) and F(101, 99) <= F(6, 5),
          'auxiliary length for conformal examples')
    check(F(99, 100)/(1+F(1, 95))**2 > F(95, 100)**2, 'conformal example lower')
    check(F(101, 100)/(1-F(1, 95))**2 < F(3, 2)*F(95, 100)**2,
          'conformal example upper')
    print('Local scales, Riccati bounds, tail and radius passed')


H = F(63, 250)
A = 1+H
D = 10**14
CLO = F(isqrt(A.numerator*D**2//A.denominator), D)
CHI = CLO+F(1, D)
K = F(3, 4)
Q = F(843, 1000)
LIP = F(1095, 1000)
TRACE = F(209, 1000)
LOGLOSS = F(34, 1000)


def down(x):
    return F((x*D)//1, D)


def up(x):
    return -down(-x)


def series(x, odd, signed=False):
    """cosh or sinhc at sqrt(x), or cos/sinc for signed=True.

    Use 12 terms and bound the omitted absolute sum by twice its first
    term. The ratios from that term onwards are below 1/2 for x <= 3.
    """
    check(0 <= x <= 3, 'series argument')
    a = -x if signed else x
    p = sum(a**j/factorial(2*j+odd) for j in range(12))
    tail = 2*x**12/factorial(24+odd)
    return down(p-tail), up(p+tail)


@lru_cache(None)
def node(i, scale):
    r = F(i, scale)
    x = r*r
    b = series(x, 0)
    s = series(x, 1)
    v = series(A*x, 0)
    w = series(A*x, 1)
    sinc = series(K*K*x, 1, True)
    cosine = series(K*K*x, 0, True)
    # (cosh(sqrt(A)*r) - cosh(r))/r^2, continued through zero.
    dc = sum((A**j-1)*x**(j-1)/factorial(2*j) for j in range(1, 12))
    dc_hi = up(dc+2*A**12*x**11/factorial(24))
    return r, b, s, v, w, sinc, cosine, dc_hi


def radial_cells(scale=1000):
    check(CLO**2 <= A <= CHI**2 and scale > 0 and scale % 1000 == 0, 'grid')
    n = 1317*scale//1000
    covered = 0
    # All bounds below are rational. Subscripts l and h denote the
    # smaller and larger endpoints of an entire closed interval.
    for i in range(n):
        _, bl, sl, vl, wl, il, cl, _ = node(i, scale)
        if bl[0] > 2:
            break   # A finer mesh may extend past arcosh(2).
        rh, _, sh, vh, wh, ih, ch, dch = node(i+1, scale)
        S = sl[0]
        V = vl[0]
        W = wh[1]
        # F/r = h*sinhc(r)/(3*(cosh(r)+1)) + dc/sinhc(r)
        fr = H*sh[1]/(3*(bl[0]+1)) + dch/S
        op = rh*fr
        # (sinhc(c*r) - sinhc(r))/r^2 is increasing.
        ah_over_r = CHI*(W-sh[0])/(rh*S)
        check(op < F(221, 1000), ('connection', i))
        ell_r = ah_over_r/(1-op)
        ell = rh*ell_r
        check(ell < F(97, 1000), ('tilt', i))
        c2 = 1-ell**2
        shc = CHI*rh*W
        check((V-shc*ell) > 0, ('normal denominator', i))
        check((1-Q)*(vh[1]+shc*ell)**2 < c2, ('normal cap', i))
        # Use both bounds on the time component of W.
        height = min(shc, CHI*W*(2-bl[0])/S)
        l2 = (1+height**2)/(c2*(1-op)**2)
        # sin(k*r)/r is decreasing. No division by r at the origin.
        zrlo = K*ih[0]
        zrhi = K*il[1]
        check(ch[0] > 0 and zrlo > 0, ('trigonometric signs', i))
        check((rh*zrhi)**2+(K*cl[1])**2*l2 < LIP**2, ('radial norm', i))
        check(zrhi**2*l2 < S**2*LIP**2, ('transverse norm', i))
        trr = fr-H*wl[0]/(3*(vh[1]+1))
        check(trr < TRACE*zrlo, ('diagonal trace', i))
        # Centering bound after division by r, also at r = 0.
        tlo = CLO*wl[0]/vh[1]
        thi = CHI*W/V
        err = ell_r/(V-shc*ell)
        b0 = F(152, 125)
        check(max(thi-b0*zrlo, b0*zrhi-tlo)+err < (tlo-err)/5,
              ('normal mean', i))
        covered += 1
    check(node(covered, scale)[1][0] > 2 and (scale != 1000 or covered == 1317),
          'the entire radius range was checked')
    op, ell = F(221, 1000), F(97, 1000)
    loss = op**2/2+op**3/(3*(1-op))+ell**2/(2*(1-ell**2))
    check(loss < LOGLOSS, 'two logarithm remainders')
    print('Radial certificate:', covered, 'closed cells covering [0, arcosh(2)]')


def gaussian_certificate():
    p = F(113, 100)
    v = p*Q
    check(0 < v < 1 and 1 < p < 2, 'moment range')
    # C=(1-Q)^(p/2), B=2 C ((1-v)^(-1/2)-1)/v.
    c0, c1 = F(351, 1000), F(352, 1000)
    check(c0**200 < (1-Q)**113 < c1**200, 'power enclosure')
    d0, d1 = F(459, 100), F(46, 10)
    check(d0**2*(1-v) < 1 < d1**2*(1-v), 'square root enclosure')
    b0, b1 = 2*c0*(d0-1)/v, 2*c1*(d1-1)/v
    check((b0-c1)/v > c1/(1-Q), 'endpoint maximizer for all k >= 1')
    check(b1*(1+2*F(1, 5)**2) < 3, 'Hermite gain')
    # lambda - z*(lambda-1-log lambda) maximized at z/(z-1).
    z = F(5, 3)
    cutoff = F(1529, 1000)
    C = F(117, 100)
    check(z*log_bounds(z/(z-1))[1] < cutoff, 'transport cutoff')
    check(cutoff**2/2 < C, 'mixed integral')
    eps = 1-1/p
    price = LOGLOSS+eps*C/(2*z)+(TRACE*LIP)**2*(2/(3-C))*(2*z)/(4*eps)
    check(price == F(3505530569681, 7168720000000) < F(49, 100), 'strict absorption')
    print('Moment and transport constants passed. Bound in (23):', price, '< 49/100')


# One-variable polynomials in t, lowest degree first.
def add(*args):
    return tuple(sum((p[j] for p in args if j < len(p)), F(0))
                 for j in range(max(map(len, args))))


def scale(c, p):
    return tuple(c * a for a in p)


def mul(*args):
    res = (F(1),)
    for p in args:
        a = [F(0)] * (len(res) + len(p) - 1)
        for j, x in enumerate(res):
            for k, y in enumerate(p):
                a[j + k] += x * y
        res = tuple(a)
    return res


def deriv(p):
    return tuple(k * p[k] for k in range(1, len(p))) or (F(0),)


def moment(p):
    """Uniform t in [-1,1], i.e. height on the round two-sphere."""
    return sum((F(p[j], j + 1) for j in range(0, len(p), 2)), F(0))


def angular(f, anisotropy):
    # h_meridian = (1-t^2) f'' - t f' + f, h_parallel = f - t f'
    t = (0, 1)
    sine2 = (1, 0, -1)
    h = add(f, scale(-1, mul(t, deriv(f))))
    k = add(h, mul(sine2, deriv(deriv(f))))
    normal_weight = (1, 0, anisotropy)
    plane_weight = add((1,), scale(anisotropy, sine2))
    det2 = moment(mul(normal_weight, k, h))
    trace2 = moment(add(mul(k, k), mul(plane_weight, h, h)))
    # J_12 Y = d_phi Y for a surface of revolution
    mixed = moment(add(mul(f, add(h, k)), scale(anisotropy, mul(sine2, h, h))))
    check(2 * det2 == mixed, "the two evaluations of the angular variation")
    # The anisotropic term only sees the axial rotation, which fixes f.
    gap = moment(add(mul(h, h), mul(k, k), scale(-1, mul(f, add(h, k)))))
    check(trace2 - mixed == gap, "angular isotropic remainder")
    return det2, trace2, gap


def angular_tests():
    f = (0, 0, 0, 1)
    det2, trace2, gap = angular(f, 2)
    check((det2, trace2, gap) == (F(4, 315), F(872, 315), F(96, 35)),
          "4/315 model")
    check(trace2 / 2 - det2 == F(48, 35), "half deficit")
    check(det2 - trace2 / 4 == -F(214, 315), "weighted test")
    check(F(4, 315) > 0 and trace2 / 2 > det2, "wrong sign versus forced cost")
    p = add(f, (0, F(-3, 5)))
    check(moment(mul(p, (0, 1))) == 0 and moment(mul(p, p)) == F(4, 175),
          "remove the first harmonic")
    check(angular(p, 2) == (det2, trace2, gap), "translation invariance")
    check(12 * (12 - 2) * moment(mul(p, p)) == gap, "degree three")
    for length in range(1, 10):
        q = tuple(((-1) ** (i // 2) * (2*i+1) if i % 2 else 0)
                  for i in range(2 * length))
        for c in (F(-1, 2), 0, 2, 117):
            result = angular(q, c)
            check(result[2] >= 0 and (length > 1) == (result[2] > 0),
                  "higher angular harmonics")
    print("Angular model   det =", det2, " K =", trace2,
          " K/2 - det =", trace2/2-det2, " det - K/4 =", det2-trace2/4)


def coordinate_angular(a):
    """Coefficient from the metric and Christoffel symbols in Section 9.3."""
    t = (0, 1)
    h1, h2 = (0, 6, 0, -8), (0, 0, 0, -2)
    height = (0, 0, 3, 0, -2)
    u = mul(h2, h2, (1, 0, -1))
    b0 = add(((F(1)+a)/3,), scale(-F(1, 5)*a, u))
    radial = add((2*(F(1)+a)/3,), scale(-F(3, 5)*a, u))
    gram = scale(F(1, 2), add(mul((1, 0, -3), height, height), scale(-1, mul(u, b0))))
    meridian = mul(h1, height, t, (2, 0, -1))
    parallel = add(mul(h2, height, t), mul(u, radial))
    return moment(add(gram, meridian, parallel))


def variable_profile():
    """Expand both sectional terms of (27) before taking their difference."""
    t = (0, 1)
    t2 = mul(t, t)
    horizontal = (1, 0, -1)
    h1 = (0, 6, 0, -8)
    h2 = (0, 0, 0, -2)
    u = mul(h2, h2, horizontal)
    # The maximum of 4 s^3 (1-s) on [0,1] occurs at s=3/4.
    check(4*F(3, 4)**3*F(1, 4) == F(27, 64) < F(1, 2), 'cutoff')
    extra = add(mul(t2, h1, h2), scale(-F(1, 2), u))
    check(extra == scale(-F(1, 2), deriv(mul(t, u))), 'angular derivative')
    part = moment(mul(add((1,), scale(-2, u)), extra))
    base = -moment(mul(add(h1, scale(-1, h2)), add(h1, scale(-1, h2))))/2
    check(part == moment(mul(u, u))/2 == F(64, 3315), 'slope of obstruction')
    threshold = -base/part
    check(threshold == F(1989, 28), 'exact critical parameter')
    for a in (0, 1, threshold, 80):
        profile = scale(a, add((1,), scale(-2, u)))
        det2 = moment(mul(h1, h2, add((1,), mul(t2, profile))))
        cost = moment(add(mul(h1, h1), mul(h2, h2), mul(profile, u)))
        # Both calculations are affine in a. Values at 0 and 1 suffice.
        check(coordinate_angular(a) == det2 == -F(4, 35)+a*F(3076, 69615),
              'coordinate expansion versus Euler class')
        check(det2-cost/2 == base+a*part, 'direct profile computation')
    check(det2 == F(238124, 69615), 'angular determinant at 80')
    print('Euler and coordinate integrals agree. Angular coefficient at 80 =', det2)
    check(det2-cost/2 == F(4016, 23205) > 0, 'positive weighted coefficient')
    print('Variable profile threshold =', threshold, 'excess at 80 =', det2-cost/2)


def tr(a):
    return tuple(zip(*a))


def product(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(row, col)) for col in tr(b))
                 for row in a)


def sub(a, b):
    return tuple(tuple(x-y for x, y in zip(u, v)) for u, v in zip(a, b))


def inv2(a):
    (x, y), (z, w) = a
    d = x*w-y*z
    return ((F(w, d), F(-y, d)), (F(-z, d), F(x, d)))


def block(a, b, c, d):
    return tuple(x+y for x, y in zip(a+c, b+d))


def ident(n):
    return tuple(tuple(int(i == j) for j in range(n)) for i in range(n))


def blocks_test():
    zero = ((0, 0), (0, 0))
    T = ((F(1, 4), F(1, 5)), (F(1, 5), F(-1, 8)))
    H = ((F(1, 3), F(1, 7)), (F(1, 7), F(2, 9)))
    C = ((2, 1), (-1, 1))
    B, D = product(T, C), product(C, H)
    A = sub(tr(inv2(C)), sub(zero, product(T, D)))
    matrix = block(A, B, D, C)
    inverse = block(tr(C), tr(sub(zero, B)), tr(sub(zero, D)), tr(A))
    check(product(matrix, inverse) == product(inverse, matrix) == ident(4),
          "symplectic inverse")
    P, Q = sub(A, tr(inv2(C))), sub(C, tr(inv2(A)))
    check(P == product(T, D), "forward mixed block")
    check(Q == product(product(D, inv2(A)), B), "reverse mixed block")
    check(P != Q and tr(A) != inv2(C), "noncommuting test is informative")
    M, N = ((F(3, 5), 0), (F(2, 5), F(4, 5))), ((1, F(2, 9)), (0, F(4, 7)))
    def plus(a, b):
        return sub(a, sub(zero, b))
    def pair(a, b):
        return sum(x*y for u, v in zip(a, b) for x, y in zip(u, v))
    mixed = pair(sub(M, N), sub(P, Q))
    check(mixed != 0 and 2*(pair(M, P)+pair(N, Q))
          == pair(plus(M, N), plus(P, Q))+mixed, "polarization")
    print("Symplectic inverse and both mixed blocks passed (algebraic test only)")


def shift_test():
    # Hyperbolic shifts by log(2), -log(2) in two scalar blocks.
    c, s = F(5, 4), F(3, 4)
    check(c*c-s*s == 1, "boost")
    C = ((c, 0), (0, c))
    B = ((s, 0), (0, -s))
    T = product(B, inv2(C))
    K = sum(x*x for row in T for x in row)
    check(K == F(18, 25), "paired shift curvature")
    check(2 / (c*c) + K == 2, "trace equality")
    check(c*c*(1-K/4) == F(41, 32) > 1, "exponential lower bound for weighted area")
    check(1 - 1/(c*c) > F(49, 100)*K, "log lower bound violates the final upper bound")
    # 2 log cosh(t) >= tanh(t)^2 follows from -log(1-x) >= x.
    print("Opposite shifts det =", c*c, " K =", K,
          " lower bound on weighted area =", c*c*(1-K/4))


def lorentz_density_test():
    """Check the graph normal and both Jacobian factors in the radial comparison.

    All Gram matrices are computed from ambient frame vectors. Squaring
    the area identity avoids the square roots in normalizing the graph.
    """
    def dot(u, v):
        return sum(a*b for a, b in zip(u, v))

    def mink(u, v):
        return dot(u[1:], v[1:]) - u[0]*v[0]

    def combine(coeffs, vectors):
        return tuple(dot(coeffs, row) for row in tr(vectors))

    def det(a):
        return a[0][0]*a[1][1]-a[0][1]*a[1][0]

    c, s = F(5, 4), F(3, 4)
    def boost(u):
        return (s*u[0], c*u[0], u[1], u[2])

    y = (c, s, 0, 0)
    W = boost((F(3, 5), F(4, 5), 0))
    E = (boost((F(-4, 5), F(3, 5), 0)), boost((0, 0, 1)))
    C = ((2, -1), (1, 3))
    I_L = ((1, F(1, 80)), (F(-1, 90), F(101, 100)))
    a = (F(1, 200), F(-1, 150))
    ell, = product((a,), inv2(I_L))
    normal = combine((1,)+ell, (y,)+E)
    kcols = [combine(k, (y,)+E) for k in tr((a,)+I_L)]
    image = [combine(v, kcols) for v in tr(C)]
    check(mink(W, W) == 1 and mink(y, y) == -1, "unit Lorentz vectors")
    check(mink(normal, W) == 0 and mink(normal, normal) == dot(ell, ell)-1,
          "normal before normalization")
    check(all(mink(v, W) == mink(v, normal) == 0 for v in image), "graph tangents")
    Z = tuple(t/normal[0] for t in normal[1:])
    U = W[1:]
    scale2 = dot(U, U)
    check(dot(Z, U) == W[0] and scale2 == 1+W[0]**2, "support value")
    spatial = [tuple(x-b*dot(U, v[1:])/scale2 for x, b in zip(v[1:], U)) for v in image]
    check(all(dot(Z, u) == v[0]/scale2 for u, v in zip(spatial, image)),
          "support derivative")
    ds2 = det([[dot(u, v)/scale2 for u in spatial] for v in spatial])
    j2 = det([[mink(u, v) for u in kcols] for v in kcols])
    area2 = det([[mink(u, v) for u in image] for v in image])
    graph2 = (1-dot(Z, Z))*scale2**3
    check(j2 == det(I_L)**2*(1-dot(ell, ell)), "Lorentz Gram determinant")
    check(0 < area2 == det(C)**2*j2 == ds2*graph2, "entire Jacobian formula")
    check(ds2 != 1 and graph2 != 1 and j2 != 1, "nontrivial density example")
    print("Lorentz normal and full density identity passed (squared areas)")


if __name__ == '__main__':
    geometry_scales()
    radial_cells()
    gaussian_certificate()
    angular_tests()
    variable_profile()
    blocks_test()
    shift_test()
    lorentz_density_test()
    print('PASS. Analytic arguments require mathematical review.')
