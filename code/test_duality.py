"""Numerical test of the Fricke duality (Theorem 1.2).

For every eta-quotient G = prod f_{a_i}^{r_i} with at most three distinct levels
a_i in {1,2,3,4,6,8,12}, gcd(a_i) = 1 and r_i in {+-1,+-2,+-3}, and every
ell in {5,7,11,13}, compare the Ramanujan-point congruence for G with that for
its dual G* = prod f_{M/a_i}^{r_i}, M = lcm(a_i). Also checks the duals of the
Hirschhorn-Sellers congruences (Corollary 1.3).

Usage: python test_duality.py
"""
import itertools
import math
from functools import reduce
import numpy as np
from qseries import euler_mod, partition_mod, dilate, mul_mod, ramanujan_point_vanishes, eta_quotient_mod

N = 1200
PRIMES = [5, 7, 11, 13]
LEVELS = [1, 2, 3, 4, 6, 8, 12]
EXPS = [-3, -2, -1, 1, 2, 3]


def main():
    tables = {}
    for ell in PRIMES:
        E, P = euler_mod(N, ell), partition_mod(N, ell)
        for a in range(1, 25):
            for r in EXPS:
                base = dilate(E if r > 0 else P, a, N)
                s = np.zeros(N + 1, dtype=np.int64)
                s[0] = 1
                for _ in range(abs(r)):
                    s = mul_mod(s, base, ell, N)
                tables[(ell, a, r)] = s

    def vanishes(levels, exps, ell):
        s = np.zeros(N + 1, dtype=np.int64)
        s[0] = 1
        for a, r in zip(levels, exps):
            s = mul_mod(s, tables[(ell, a, r)], ell, N)
        return ramanujan_point_vanishes(s, sum(a * r for a, r in zip(levels, exps)), ell)

    tested = hits = 0
    mismatches = []
    for size in (1, 2, 3):
        for supp in itertools.combinations(LEVELS, size):
            if reduce(math.gcd, supp) != 1:
                continue
            M = reduce(lambda x, y: x * y // math.gcd(x, y), supp)
            dual = [M // a for a in supp]
            for ev in itertools.product(EXPS, repeat=size):
                for ell in PRIMES:
                    A, B = vanishes(supp, ev, ell), vanishes(dual, ev, ell)
                    tested += 1
                    hits += A
                    if A != B:
                        mismatches.append((supp, ev, ell, A, B))
    print(f"pairs tested: {tested}; Ramanujan-point congruences: {hits}; mismatches: {len(mismatches)}")
    for m in mismatches[:10]:
        print("  mismatch:", m)

    # Corollary 1.3: duals of Hirschhorn-Sellers a_k = f2^(k-1)/f1^k
    for k, r_dual in [(3, 6), (4, 4), (5, 2)]:
        s = eta_quotient_mod([(1, k - 1), (2, -k)], 3000, 7)
        print(f"f1^{k-1}/f2^{k}: coefficients at 7n+{r_dual} all 0 mod 7: {not s[r_dual::7].any()}")


if __name__ == "__main__":
    main()
