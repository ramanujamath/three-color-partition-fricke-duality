"""Numerical search behind Conjecture 1.4.

Finds all (ell; a <= b <= c) with gcd(a,b,c) = 1, ell not dividing abc, such that
the coefficients of 1/(f_a f_b f_c) vanish mod ell on a residue class mod ell.

Usage:
  python search_triples.py --cmax 48 --pmax 37            # Ramanujan point only
  python search_triples.py --cmax 24 --pmax 23 --all-residues
  python search_triples.py --cmax 16 --pmax 101
"""
import argparse
import math
import numpy as np
from qseries import partition_mod, dilate, mul_mod


def primes_between(lo, hi):
    return [p for p in range(lo, hi + 1) if p > 1 and all(p % q for q in range(2, int(p ** .5) + 1))]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cmax", type=int, default=24)
    ap.add_argument("--pmax", type=int, default=23)
    ap.add_argument("--min-terms", type=int, default=40,
                    help="minimum number of terms checked in each residue class")
    ap.add_argument("--all-residues", action="store_true")
    args = ap.parse_args()

    hits = []
    for ell in primes_between(5, args.pmax):
        N = max(args.min_terms * ell, 600)
        P = partition_mod(N, ell)
        st = {a: dilate(P, a, N) for a in range(1, args.cmax + 1)}
        inv24 = pow(24, -1, ell)
        for a in range(1, args.cmax + 1):
            if a % ell == 0:
                continue
            for b in range(a, args.cmax + 1):
                if b % ell == 0:
                    continue
                ab = mul_mod(st[a], st[b], ell, N)
                for c in range(b, args.cmax + 1):
                    if c % ell == 0 or math.gcd(math.gcd(a, b), c) != 1:
                        continue
                    s = mul_mod(ab, st[c], ell, N)
                    residues = range(ell) if args.all_residues else [((a + b + c) * inv24) % ell]
                    zero = [r for r in residues if not s[r::ell].any()]
                    if zero:
                        hits.append((ell, (a, b, c), zero))
                        print(f"ell={ell:>3}  (a,b,c)={(a, b, c)}  residues={zero}", flush=True)
    print(f"{len(hits)} congruence(s) found")


if __name__ == "__main__":
    main()
