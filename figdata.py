"""Data for the figure: limit curves C(s) from the walk Monte Carlo, and finite-N means of K_N(Ns)/N."""
import os, sys, subprocess
os.environ['OMP_NUM_THREADS'] = '1'
os.environ['OPENBLAS_NUM_THREADS'] = '1'
import numpy as np
from multiprocessing import Pool
from scipy.linalg import eigh_tridiagonal

SG = np.arange(0, 61) * 0.1          # plotting grid


KMAX = 200
NS, DS = 700, 0.02


def run(rng, k0, t, up_f, dn_f, absorb, area):
    """Vectorised walk from k0 up to the times t.  area: 'exp' for int e^u k du, 'disc' for int e^(u-t) k du.
    Returns (final state, -1 if the walk passed KMAX; area)."""
    n = len(t)
    end = np.full(n, -1)
    out = np.zeros(n)
    idx = np.arange(n)
    k = k0.astype(float)
    u = np.zeros(n)
    acc = np.zeros(n)
    tt = t.copy()
    while idx.size:
        up, dn = up_f(k), dn_f(k)
        h = rng.standard_exponential(idx.size) / (up + dn)
        last = u + h >= tt
        v = np.where(last, tt, u + h)
        if area == 'exp':
            acc += k * (np.exp(v) - np.exp(u))
        else:
            acc = k + (acc - k) * np.exp(-(v - u))
        u = v
        step = np.where(rng.random(idx.size) * (up + dn) < up, 1.0, -1.0)
        k = np.where(last, k, k + step)
        gone = (k == 0) if absorb else np.zeros(idx.size, bool)
        fin = last | gone
        end[idx[fin]] = k[fin]
        out[idx[fin]] = acc[fin]
        keep = ~(fin | (k > KMAX))
        idx, k, u, acc, tt = idx[keep], k[keep], u[keep], acc[keep], tt[keep]
    return end, out


def walk(seed):
    rng = np.random.default_rng([7, seed])
    n = 100000
    s = DS * np.arange(NS + 1)
    one = np.ones(n, int)
    # GUE: t ~ Exp(2), walk J absorbed at 0
    t = rng.exponential(0.5, n)
    d = np.exp(-t)
    end, A = run(rng, one, t, lambda k: k * (k + 1), lambda k: k * k, True, 'exp')
    g = np.zeros(NS + 1)
    m = end == 0
    for j0 in range(0, m.sum(), 2000):
        dd, AA = d[m][j0:j0 + 2000, None], A[m][j0:j0 + 2000, None]
        g += np.clip(s - 1 + dd - 2 * dd * AA, 0, 2 * dd).sum(0)
    hg = (2 / 3) * (1 - np.clip(1 - s, 0, None) ** 3) - 0.5 * g / n
    # GOE: walks U and R
    U = (lambda k: (2 * k + 1) * (k + 1), lambda k: 2 * k * k)
    R = (lambda k: (2 * k - 1) * (k + 1), lambda k: 2 * k * (k - 1))
    t = rng.exponential(1 / 3, n)
    d = np.exp(-t)
    end, A = run(rng, 0 * one, t, U[0], U[1], False, 'exp')
    V1 = np.sort((1 - d + 2 * d * A)[end == 0])
    T = rng.exponential(1.0, n)
    rT, X = run(rng, one, T, R[0], R[1], False, 'disc')
    ok = rT > 0
    t = rng.exponential(1 / 3, ok.sum())
    d = np.exp(-t)
    end, A = run(rng, rT[ok], t, U[0], U[1], False, 'exp')
    V2 = np.sort((1 - d + 2 * d * (A + X[ok]))[end == 0])
    ho = (2 / 3) * (np.searchsorted(V1, s) - np.searchsorted(V2, s)) / n
    return np.stack([s, hg, ho], 1)


def finite(arg):
    beta, N, seed = arg
    rng = np.random.default_rng([beta, N, seed])
    d = rng.standard_normal(N) * np.sqrt(2.0 / (beta * N))
    e = np.sqrt(rng.chisquare(beta * np.arange(N - 1, 0, -1)) / (beta * N))
    w, V = eigh_tridiagonal(d, e)
    ph = np.exp(-1j * np.outer(w, N * SG)) * V[0][:, None]
    psi = V @ ph.real + 1j * (V @ ph.imag)
    return (np.arange(N) @ (np.abs(psi) ** 2)) / N


if __name__ == '__main__':
    with Pool(56) as p:
        H = np.array(p.map(walk, range(112)))
        sg = H[0, :, 0]
        C = []
        for col in (1, 2):
            h = H[:, :, col].mean(0)
            out = []
            for s in SG:
                th = np.linspace(0, np.pi / 2, 4001)[:-1] + np.pi / 16000
                a = np.cos(th)       # E = 2 sin(theta), dE = 2 a dtheta
                v = s / a
                hv = np.where(v <= sg[-1], np.interp(v, sg, h), h[sg > 10].mean())
                out.append(4 / np.pi * np.sum(a ** 4 * hv) * (np.pi / 2 / 4000))
            C.append(out)
            print('h tail', col, h[sg > 10].mean(), 'L', 0.75 * h[sg > 10].mean(), flush=True)
        F = {}
        for beta in (2, 1):
            for N, M in ((100, 2240), (1000, 448)):
                R = np.array(p.map(finite, [(beta, N, k) for k in range(M)]))
                F[beta, N] = R.mean(0)
                print('done', beta, N, 'max se', (R.std(0) / np.sqrt(M)).max(), flush=True)
    print('BEGIN')
    print('s gue goe gue100 gue1000 goe100 goe1000')
    for i, s in enumerate(SG):
        print(' '.join(['%.1f' % s] + ['%.5f' % v for v in (C[0][i], C[1][i], F[2, 100][i], F[2, 1000][i], F[1, 100][i], F[1, 1000][i])]))
    print('END')
