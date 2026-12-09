# Ramanujan congruences for three-colour partitions and a Fricke duality for eta-quotients


Let $f_k = (q^k;q^k)_\infty$ and define $c_{a,b,c}(n)$ by

$$\sum_{n\ge0} c_{a,b,c}(n)\,q^n = \frac{1}{f_a f_b f_c},$$

the number of three-colour partitions of $n$ whose colours use only multiples of $a$, $b$, $c$.

## Main results

**Theorem 1.1.** For all $n \ge 0$:

| congruence | | dual congruence |
|---|---|---|
| $c_{1,4,6}(7n+6) \equiv 0 \pmod 7$ | ↔ | $c_{2,3,12}(7n+1) \equiv 0 \pmod 7$ |
| $c_{1,1,2}(7n+6) \equiv 0 \pmod 7$ | ↔ | $c_{1,2,2}(7n+4) \equiv 0 \pmod 7$ |
| $c_{1,1,3}(11n+8) \equiv 0 \pmod{11}$ | ↔ | $c_{1,3,3}(11n+9) \equiv 0 \pmod{11}$ |

Each is proved by reducing to $F\mid U_\ell \equiv F\mid T_\ell \pmod\ell$ for a cusp form $F$ and checking coefficients up to the Sturm bound.

**Theorem 1.2 (Fricke duality).** Let $G=\prod f_{a_i}^{r_i}$, $M=\operatorname{lcm}(a_i)$, $G^*=\prod f_{M/a_i}^{r_i}$. For every prime $\ell\ge5$ with $\ell\nmid M$, $G$ has a Ramanujan congruence at the Ramanujan point modulo $\ell$ if and only if $G^*$ does.

**Corollary 1.3.** Applying this to the Hirschhorn–Sellers congruences for $f_2^{k-1}/f_1^k$ gives congruences mod 7 for $f_1^{k-1}/f_2^{k}$ at $7n+6$, $7n+4$, $7n+2$ ($k=3,4,5$).

**Conjecture 1.4.** For $\ell \ge 5$ prime, $\gcd(a,b,c)=1$ and $\ell \nmid abc$, the only Ramanujan congruences for $1/(f_af_bf_c)$ are the six above plus the classical $p_{-3}(11n+7)$ and $p_{-3}(17n+15)$.

## Repository contents

```
paper/
  three_color_congruences.tex   LaTeX source (amsart)
  three_color_congruences.pdf   compiled draft
code/
  qseries.py         shared q-series routines (exact and mod p)
  verify_sturm.py    rigorous Sturm-bound check of Theorem 1.1
  search_triples.py  search behind Conjecture 1.4
  test_duality.py    numerical test of Theorem 1.2 and Corollary 1.3
```

## Reproducing the computations

Requires Python 3.8+ and NumPy.

```bash
cd code
python verify_sturm.py                                 # Theorem 1.1, under a second
python search_triples.py --cmax 24 --pmax 23 --all-residues
python search_triples.py --cmax 48 --pmax 37           # slower
python search_triples.py --cmax 16 --pmax 101
python test_duality.py                                 # about 2 minutes
```

Expected output of `verify_sturm.py`:

```
ell    (a,b,c) class   k     N  index  Sturm  n_max checked fail
  7  (1, 4, 6)     6   9  1152   2304   1728    502      72    0
  7 (2, 3, 12)     1   9  1152   2304   1728    500      72    0
  7  (1, 1, 2)     6   9   192    384    288     84      12    0
  7  (1, 2, 2)     4   9    48     96     72     20       3    0
 11  (1, 1, 3)     8  15   864   1728   2160    988      90    0
 11  (1, 3, 3)     9  15   864   1728   2160    988      90    0
ALL CONGRUENCES VERIFIED
```

`test_duality.py` tests 22,056 pairs $(G, G^*)$ and finds 383 Ramanujan-point congruences with no mismatches.

## Status

This is a draft. Open items are marked `% TODO` in the LaTeX source: some bibliographic details, and pinning down the exact reference for the integrality of the Fricke involution used in the proof of Theorem 1.2.

## Contact

