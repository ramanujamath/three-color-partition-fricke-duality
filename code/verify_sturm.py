"""Rigorous verification of Theorem 1.1 (Sturm-bound check).

For a triple (a,b,c) and prime ell, the congruence c_{a,b,c}(ell n + r) = 0 (mod ell)
is equivalent to F|U_ell = 0 (mod ell) for the cusp form
    F = (eta(24a tau) eta(24b tau) eta(24c tau))^(ell-1),
of weight k = 3(ell-1)/2 on Gamma_0(N), N the least level allowed by
Gordon-Hughes-Newman. Since k >= 2, F|U_ell = F|T_ell (mod ell), and F|T_ell is a
cusp form on the same group, so Sturm's bound k*[SL2(Z):Gamma_0(N)]/12 applies.
This script computes N, the bound, and checks every needed coefficient exactly.

Usage: python verify_sturm.py
"""
import math
from fractions import Fraction
from qseries import eta_product_exact

CASES = [(7, (1, 4, 6)), (7, (2, 3, 12)), (7, (1, 1, 2)), (7, (1, 2, 2)),
         (11, (1, 1, 3)), (11, (1, 3, 3))]


def prime_factors(n):
    ps, p = [], 2
    while p * p <= n:
        if n % p == 0:
            ps.append(p)
            while n % p == 0:
                n //= p
        p += 1
    if n > 1:
        ps.append(n)
    return ps


def ghn_level(deltas, r):
    L = 1
    for d in deltas:
        L = L * d // math.gcd(L, d)
    N = L
    while True:
        if (sum(d * x for d, x in zip(deltas, r)) % 24 == 0
                and sum((N // d) * x for d, x in zip(deltas, r)) % 24 == 0):
            return N
        N += L


def index_gamma0(N):
    m = Fraction(N)
    for p in prime_factors(N):
        m *= Fraction(p + 1, p)
    return int(m)


def main():
    ok_all = True
    print(f"{'ell':>3} {'(a,b,c)':>10} {'class':>5} {'k':>3} {'N':>5} {'index':>6} "
          f"{'Sturm':>6} {'n_max':>6} {'checked':>7} {'fail':>4}")
    for ell, lv in CASES:
        deltas, r = [24 * a for a in lv], [ell - 1] * 3
        k = sum(r) // 2
        N = ghn_level(deltas, r)
        assert N % ell != 0
        mu = index_gamma0(N)
        sturm = k * mu // 12
        shift = sum(lv) * (ell - 1)          # F = sum b(n) q^(24n + shift)
        n_max = (ell * sturm - shift) // 24 + 1
        b = eta_product_exact(lv, ell - 1, n_max + 2)
        cls = [n for n in range(len(b)) if (24 * n + shift) % ell == 0]
        fails = sum(1 for n in cls if b[n] % ell)
        ok_all &= fails == 0
        print(f"{ell:>3} {str(lv):>10} {cls[0] % ell:>5} {k:>3} {N:>5} {mu:>6} "
              f"{sturm:>6} {n_max:>6} {len(cls):>7} {fails:>4}")
    print("ALL CONGRUENCES VERIFIED" if ok_all else "FAILURE")


if __name__ == "__main__":
    main()
