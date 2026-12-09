"""Shared q-series helpers: Euler's product f_k = (q^k; q^k)_inf and its inverse,
exactly over the integers or modulo a prime."""
import numpy as np


def pentagonal(N):
    """Coefficients of (q;q)_inf up to q^N, as a dict {exponent: +-1}."""
    out = {0: 1}
    k = 1
    while True:
        p1, p2 = k * (3 * k - 1) // 2, k * (3 * k + 1) // 2
        if p1 > N:
            break
        out[p1] = out.get(p1, 0) + (-1) ** k
        if p2 <= N:
            out[p2] = out.get(p2, 0) + (-1) ** k
        k += 1
    return out


def euler_mod(N, ell):
    """(q;q)_inf mod ell as an int64 array of length N+1."""
    e = np.zeros(N + 1, dtype=np.int64)
    for k, v in pentagonal(N).items():
        e[k] = v % ell
    return e


def partition_mod(N, ell):
    """1/(q;q)_inf = sum p(n) q^n mod ell, via the pentagonal recurrence."""
    pent = sorted(k for k in pentagonal(N) if k > 0)
    signs = pentagonal(N)
    P = np.zeros(N + 1, dtype=np.int64)
    P[0] = 1
    for n in range(1, N + 1):
        s = 0
        for k in pent:
            if k > n:
                break
            s -= signs[k] * P[n - k]
        P[n] = s % ell
    return P


def dilate(f, a, N):
    """f(q^a) truncated at q^N."""
    g = np.zeros(N + 1, dtype=np.int64)
    g[::a] = f[: N // a + 1]
    return g


def mul_mod(f, g, ell, N):
    return np.convolve(f, g)[: N + 1] % ell


def eta_quotient_mod(levels_exps, N, ell):
    """prod_a f_a^{r_a} mod ell up to q^N, for a list of (a, r_a)."""
    E = euler_mod(N, ell)
    P = partition_mod(N, ell)
    s = np.zeros(N + 1, dtype=np.int64)
    s[0] = 1
    for a, r in levels_exps:
        base = dilate(E if r > 0 else P, a, N)
        for _ in range(abs(r)):
            s = mul_mod(s, base, ell, N)
    return s


def eta_product_exact(levels, power, N):
    """Exact integer coefficients of prod_{a in levels} f_a^power up to q^N."""
    s = [0] * (N + 1)
    s[0] = 1
    pent = pentagonal(N)
    for a in levels:
        pe = {a * k: v for k, v in pent.items() if a * k <= N}
        for _ in range(power):
            t = [0] * (N + 1)
            for sh, v in pe.items():
                for i in range(N + 1 - sh):
                    if s[i]:
                        t[i + sh] += v * s[i]
            s = t
    return s


def ramanujan_point_vanishes(series, S, ell):
    """True if every coefficient c(n) with 24n + S = 0 (mod ell) is 0 mod ell."""
    r = (-S * pow(24, -1, ell)) % ell
    return not series[r::ell].any()
