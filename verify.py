"""Exact checks of every finite computation used in the paper.
Usage: python3 verify.py [cert|plateau|gue|goe]  (no argument: all)."""
import sys
from fractions import Fraction as Q
from math import isqrt
import sympy as sp

s, i, y, x = sp.symbols('s i y x')
R = sp.Rational
ok_all = True


def report(name, ok, extra=''):
    global ok_all
    ok_all &= bool(ok)
    print(('PASS ' if ok else 'FAIL ') + name + ' ' + extra, flush=True)


# ---------- polynomial certificates ----------
def mapped(expr, var, lo, hi):
    """Map var in [lo,hi] (hi None: [lo,oo)) to x>=0 and clear denominators."""
    t = sp.Symbol('t_' + var.name, nonnegative=True)
    P = sp.Poly(expr, var)
    if hi is None:
        return sp.expand(expr.subs(var, lo + t)), t
    d = P.degree()
    new = 0
    for (k,), c in P.terms():
        new += c * (lo + hi * t) ** k * (1 + t) ** (d - k)
    return sp.expand(new), t


def nonneg(name, expr, boxes, strict=True):
    """boxes: list of (var, lo, hi). All coefficients >=0, constant term >0 if strict."""
    e = expr
    ts = []
    for var, lo, hi in boxes:
        e, t = mapped(e, var, lo, hi)
        ts.append(t)
    P = sp.Poly(e, *ts)
    cs = P.coeffs()
    const = P.coeff_monomial(1)
    good = all(c >= 0 for c in cs) and (const > 0 if strict else True)
    nz = [c for c in cs if c != 0]
    report(name, good, 'mincoef=%s const=%s deg=%s' % (min(nz), const, P.degree_list()))


def poly_of(expr, factor):
    num, den = sp.fraction(sp.cancel(sp.together(expr * factor)))
    assert den.is_number and den > 0, ('not polynomial', den)
    return sp.expand(num / den)


def certificates():
    A = (1 - s / 2) ** 2 * (1 + R(2, 5) * s ** 2)
    u, m = R(14, 25), R(3, 250)
    K = 1 + m / (1 - u) ** 3
    P = (1 + 344 * s - 1190 * s ** 2 + 1174 * s ** 3 - 209 * s ** 4 - 184 * s ** 5) / 1000
    B, D0 = s + R(9, 10), s + R(1, 2)
    om = s / B
    w = s / (s + R(1, 2))

    # lower functions G on (1,oo): need -(DG)_i/G_i >= 0
    logG = -3 / (s + R(3, 8)) + (i - 1) / (s * (s + R(1, 2)))
    up = (3 * i + 2) / (3 * i - 1) * w ** 2
    dn = (3 * i - 4) / (3 * i - 1) / w ** 2
    for label, expr in (('i=1', ((2 - s) * (-3 / (s + R(3, 8))) - 2 * (R(5, 2) * w ** 2 - 1))),
                        ('i>=2', (2 * i - s) * logG - (2 * i - 1) * (i + 1) * (up - 1)
                         - 2 * i * (i - 1) * (dn - 1))):
        e = -expr
        if label == 'i=1':
            f = poly_of(e.subs(i, 1), R(2, 3) * (s + R(3, 8)) * s ** 2 * (s + R(1, 2)) ** 2)
            nonneg('G s>1 ' + label, f, [(s, 1, None)])
        else:
            f = poly_of(e, (i - R(1, 3)) * (s + R(3, 8)) * s ** 2 * (s + R(1, 2)) ** 2)
            f = sp.expand(f.subs(i, 2 + y))
            nonneg('G s>1 ' + label, f, [(y, 0, None), (s, 1, None)])

    # upper functions, generic i: (QW)_i/W_i > 0
    logW = -3 / (s + R(1, 2)) + (i - 1) * R(9, 10) / (s * B)
    rp = (2 * i + 1) / (2 * i - 1) * om
    rm = (2 * i - 3) / (2 * i - 1) / om
    ratio = (2 * i + 1 - s) * logW + 2 - (2 * i + 1) * (i + 1) * (rp - 1) - 2 * i ** 2 * (rm - 1)
    f = poly_of(ratio, (i - R(1, 2)) * D0 * s * B)
    f2 = sp.expand(f.subs(i, 2))
    nonneg('W i=2 formula [0,1]', f2, [(s, 0, 1)])
    nonneg('W i=2 formula [1,oo)', f2, [(s, 1, None)])
    nonneg('W i>=3 [0,1]', sp.expand(f.subs(i, 3 + y)), [(y, 0, None), (s, 0, 1)])
    g = sp.expand(f.subs(i, 3 + y * s))
    nonneg('W i>=3 s>=1 y in[0,2]', g, [(y, 0, 2), (s, 1, None)])
    nonneg('W i>=3 s>=1 y>=2', g, [(y, 2, None), (s, 1, None)])

    # actual neighbours on [0,u] and [u,1]
    W0a = (1 - s) ** 3 + m
    W0b = K * (1 - s) ** 3
    W2 = 3 / (120 * D0 ** 3) * om
    W3 = 5 / (120 * D0 ** 3) * om ** 2
    J0 = B * D0 ** 3
    G1 = A
    G2 = A * s / (1 + s)
    s0 = 3 * m - P
    s1 = (3 - s) * sp.diff(P, s) + 10 * P - 6 * W2 - 2 * W0a + G1
    s2 = (5 - s) * sp.diff(W2, s) + 2 * W2 - 15 * (W3 - W2) - 8 * (P - W2) + R(2, 3) * G2
    # check the operator identities used for s1, s2
    Q1 = (3 - s) * sp.diff(P, s) + 2 * P - 6 * (W2 - P) - 2 * (W0a - P) + G1
    report('state 1 operator', sp.simplify(Q1 - s1) == 0)
    f0 = poly_of(s0, 1)
    f1 = poly_of(s1, J0)
    f2b = poly_of(s2, (1 + s) * J0 * B * D0)
    for k in range(4):
        lo, hi = u * k / 4, u * (k + 1) / 4
        nonneg('3m-P part %d' % k, f0, [(s, lo, hi)])
        nonneg('state1 [0,u] part %d' % k, f1, [(s, lo, hi)])
        nonneg('state2 [0,u] part %d' % k, f2b, [(s, lo, hi)])
    f3 = poly_of(A - 2 * W0b - 6 * W2, J0)
    nonneg('state1 [u,1]', f3, [(s, u, 1)])
    report('W0 solves state 0 on (u,1)',
           sp.simplify((1 - s) * sp.diff(W0b, s) + 3 * W0b) == 0)
    report('W0 state 0 on (0,u)',
           sp.simplify((1 - s) * sp.diff(W0a, s) + 3 * W0a - P - (3 * m - P)) == 0)
    report('P(u)<0', P.subs(s, u) < 0, str(P.subs(s, u)))
    mx = max(R(3 * k - 1, 2) * R(8, 9) ** (k - 1) for k in range(1, 400))
    report('max (3i-1)(8/9)^(i-1)/2 < 51/10', mx < R(51, 10), str(float(mx)))
    report('G jump at 1', R(3, 20) * R(51, 10) < R(7, 20) * R(11, 8) ** 3)
    report('6W2(1)<G1(1+)', (6 * W2).subs(s, 1) < R(6, 40) / R(11, 8) ** 3)
    report('A(1)-6W2(1)>0', A.subs(s, 1) - (6 * W2).subs(s, 1) > 0)
    report('lower bound at u exceeds m', (1 - u) ** 3 - u / 9 > m,
           str((1 - u) ** 3 - u / 9))


# ---------- plateau enclosures ----------
def plateaus():
    out = []
    for start in (Q(0), Q(1)):
        r = start
        for k in range(127, 0, -1):
            r = Q(k * k) / (3 + k * k + k * (k + 1) * (1 - r))
        out.append((1 - r) / 2)
    lo, hi = min(out), max(out)
    report('GUE plateau', Q(40337098, 10 ** 8) < lo and hi < Q(40337102, 10 ** 8),
           '%.12f %.12f' % (float(lo), float(hi)))
    M = 10 ** 20
    m = 2048
    pi = [None, Q(1)]
    # G_k = pi_k/(2k), pi_{k+1}/pi_k = (2k-1)/(2k); fixed point with outward rounding
    pl, ph = [0, M], [0, M]
    for k in range(1, m):
        pl.append(pl[k] * (2 * k - 1) // (2 * k))
        ph.append(-(-ph[k] * (2 * k - 1) // (2 * k)))
    rl, rh, zl, zh = 0, M, 0, ph[m]
    for k in range(m - 1, 0, -1):
        num = 2 * k * k
        c = (2 * k + 1) * (k + 1)
        den_l = (3 + num) * M + c * (M - rl)
        den_h = (3 + num) * M + c * (M - rh)
        rl = num * M * M // den_l
        rh = -(-num * M * M // den_h)
        gl = pl[k] // (2 * k)
        gh = -(-ph[k] // (2 * k))
        zl = rl * (gl + zl) // M
        zh = -(-rh * (gh + zh) // M)
    Llo = Q(3, 2) * (1 - Q(zh, M)) / (4 - Q(rl, M))
    Lhi = Q(3, 2) * (1 - Q(zl, M)) / (4 - Q(rh, M))
    report('GOE plateau', Q(34111682, 10 ** 8) < Llo and Lhi < Q(34111695, 10 ** 8),
           '%.12f %.12f' % (float(Llo), float(Lhi)))


# ---------- GUE peak enclosure ----------
def gue():
    n = 512
    M = n * 10 ** 6

    a_lo, a_hi = [], []
    for k in range(n + 1):
        v = M * M * (n * n - k * k) // (n * n)
        r = isqrt(v)
        a_lo.append(r)
        a_hi.append(r if r * r == v else r + 1)

    def D(zn, zd):
        """floor(M*max(1,zn/zd)^-3)"""
        if zn <= zd:
            return M
        return M * zd ** 3 // zn ** 3

    res = {}
    for s0 in (Q(71, 100), Q(76, 100)):
        p, q = s0.numerator, s0.denominator
        sM = Q(M) * s0
        pos_lo = pos_hi = Q(0)
        for k in range(n):
            al, ah = a_lo[k + 1], a_hi[k]
            pos_lo += 2 * max(Q(al) - sM, 0) ** 2 / Q(M) ** 2
            pos_hi += 2 * max(Q(ah) - sM, 0) ** 2 / Q(M) ** 2
        neg_lo = neg_hi = 0
        for k in range(n):
            al, ah = a_lo[k + 1], a_hi[k]
            for j in range(n):
                # delta in [j/n,(j+1)/n]
                if al == 0:
                    neg_hi += ah * ah * M // 3 // M // M + 1
                    continue
                if j == 0:
                    neg_hi += ah * ah * 1 // (3 * n * M) + 1
                    continue
                # z=(s/a-1)/delta; z+c over 2
                def zfrac(a, jj):
                    return (p * M - q * a) * n, q * a * jj
                cands = [zfrac(a, jj) for a in (al, ah) for jj in (j, j + 1)]
                zmin = min(cands, key=lambda t: Q(*t))
                zmax = max(cands, key=lambda t: Q(*t))

                def D2(z, c):
                    zn, zd = z
                    return D(zn + c * zd, 2 * zd)
                cube_lo = M * j ** 3 // n ** 3
                cube_hi = M * (j + 1) ** 3 // n ** 3
                up = D2(zmin, 1) - max(cube_lo, D2(zmax, 3)) + 1
                dn = D2(zmax, 1) - max(cube_hi, D2(zmin, 3)) - 1
                up = max(up, 0)
                dn = max(dn, 0)
                neg_hi += -(-ah * ah * (j + 1) * up // (3 * n * M * M))
                neg_lo += al * al * j * dn // (3 * n * M * M)
        nn = n * n
        low = pos_lo / n - Q(neg_hi, M * nn) - Q(16, 1000)
        high = pos_hi / n - Q(neg_lo, M * nn)
        res[s0] = (low, high)
        print('s=', float(s0), 'C\'/(4c) in', float(low), float(high), flush=True)
    report('GUE slope positive at 0.71', res[Q(71, 100)][0] > Q(55, 10000))
    report('GUE slope negative at 0.76', res[Q(76, 100)][1] < -Q(55, 10000))
    r2 = []
    for start in (Q(0), Q(1)):
        r = start
        for k in range(127, 0, -1):
            r = Q(k * k) / (2 + k * k + k * (k + 1) * (1 - r))
        r2.append(r)
    report('E exp(-2 tau) < 0.248', max(r2) < Q(248, 1000), str(float(max(r2))))


# ---------- GOE peak enclosure ----------
def goe():
    N = 50
    g = [[Q(0)] * N for _ in range(N + 3)]
    F = [[Q(0)] * N for _ in range(N + 3)]
    g[1][0] = Q(1)
    F[0][0] = Q(1)
    for j in range(N - 1):
        for k in range(1, N + 1):
            v = 2 * k
            jg = (2 * k - 1) * (k + 1) * (g[k + 1][j] - g[k][j])
            if k > 1:
                jg += 2 * k * (k - 1) * (g[k - 1][j] - g[k][j])
            rhs = jg + (2 * v + 1) * j * g[k][j]
            if j:
                rhs -= (v + 1) * (j - 1) * g[k][j - 1]
            g[k][j + 1] = rhs / (v * (j + 1))
        for k in range(0, N + 1):
            v = 2 * k + 1
            jf = (2 * k + 1) * (k + 1) * (F[k + 1][j] - F[k][j])
            if k:
                jf += 2 * k * k * (F[k - 1][j] - F[k][j])
            src = -Q(k, 2 * k - 1) * g[k][j] if k else 0
            rhs = jf - 2 * F[k][j] + src + (2 * v + 1) * j * F[k][j]
            if j:
                rhs -= (v + 1) * (j - 1) * F[k][j - 1]
            F[k][j + 1] = rhs / (v * (j + 1))
    for name, c, vel, bound, first in (('g', g, lambda k: 2 * k, Q(1, 10 ** 8), 1),
                                       ('F', F, lambda k: 2 * k + 1, Q(18, 10 ** 5), 0)):
        worst = max(49 * vel(k) * abs(c[k][49]) / Q(2) ** 48
                    + 48 * (vel(k) + 1) * abs(c[k][48]) / Q(2) ** 49
                    for k in range(first, N + 1))
        report('residual ' + name, worst < bound, str(float(worst)))
    p = F[0][:49]
    report('p bounds', sum(abs(c) / 2 ** k for k, c in enumerate(p)) < 4 and
           sum(k * abs(c) / Q(2) ** (k - 1) for k, c in enumerate(p) if k) < 8)
    M = 10 ** 14
    pc = [c.numerator * M // c.denominator for c in p][::-1]

    def horner(z):
        acc = 0
        for c in pc:
            acc = acc * z // M + c
        return acc
    n = 131072
    tot = 0
    for k in range(n):
        tot += horner(k * M // (n + k))
    integral = Q(tot, M * n) + Q(1, 10 ** 4) + Q(8, n) + Q(1, 10 ** 10)
    exterior = integral - 2 * Q(34111682, 10 ** 8) / 3
    report('exterior mass < 0.021', exterior < Q(21, 1000), str(float(exterior)))
    out = {}
    for s0 in (Q(68, 100), Q(75, 100)):
        sM = s0.numerator * M // s0.denominator
        P, q = s0.numerator, s0.denominator
        cells = isqrt((q * q - P * P) * n * n // (q * q))
        tot = 0
        for k in range(cells):
            a2 = (n * n - k * k)
            a = isqrt(a2 * M * M // (n * n))
            z = sM * M // (a + sM)
            tot += a2 * horner(z)
        val = Q(tot, M * n ** 3)
        out[s0] = val
        print('s=', float(s0), 'sum', float(val), flush=True)
        err = Q(1, 10 ** 4) + Q(30, n) + Q(1, 10 ** 10)
        # omitted part lies in [-0.021 s^4/sqrt(1-s^2), 0]
        tail2 = Q(21, 1000) ** 2 * s0 ** 8 / (1 - s0 ** 2)
        if s0 == Q(68, 100):
            low = val - err
            report('GOE slope positive at 0.68', low > 0 and low ** 2 > tail2, str(float(low)))
        else:
            report('GOE slope negative at 0.75', val + err < 0, str(float(val + err)))


which = sys.argv[1:] or ['cert', 'plateau', 'gue', 'goe']
for name in which:
    {'cert': certificates, 'plateau': plateaus, 'gue': gue, 'goe': goe}[name]()
print('ALL PASS' if ok_all else 'SOME FAILED')
