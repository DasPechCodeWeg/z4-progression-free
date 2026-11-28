# Progression-free sets in Z_4^n larger than 3^n

**Claim.** There are subsets of Z_4^n with no three distinct points x, y, z satisfying x + z = 2y (mod 4) of size at least
3.0205^(n - o(n)). This contradicts the conjecture r_3(Z_4^n) = (3 - o(1))^n of Elsholtz and Pach
(*Caps and progression-free sets in Z_m^n*, Des. Codes Cryptogr. 88 (2020); Conjecture 3.10 in the journal version, 3.9 in arXiv:1903.08266).

**Status (28 November 2026).** Found by an AI-assisted computer search (Claude) run by Ewoud Storm van 's Gravesande.
Checked by several independent scripts.

**Not a first.** After I wrote to the authors, I learned that the failure of the conjecture, and an 82-point example in
dimension 4, have been known to them since 2023. I do not know a published reference for it. What may still be useful here:
the larger sets in dimensions 5 to 7, the proof that 82 is the exact maximum in dimension 4, the fast search (see `search/`),
and the sets for other moduli.

## The witness

`z4_4_82.json` holds 82 points of Z_4^4 that are *non-mid-point reducible* in the sense of Elsholtz, Proske and Sauermann
(arXiv:2401.12802, Definitions 2.1 and 2.3): the set can be emptied by repeatedly deleting a point y for which no two distinct
remaining points x, z satisfy x + z = 2y. Their Proposition 2.4 turns such a set S in Z_m^d into progression-free subsets of
Z_m^n of size |S|^(n/d - O(log n)). Here 82^(1/4) = 3.0092 > 3. (That preprint was later merged into arXiv:2406.12290, which no
longer contains the proposition, so the direct proof below is the one to rely on.)

Larger sets from the same search: 247 points in Z_4^5, 754 in Z_4^6, 2294 in Z_4^7 (rate 2294^(1/7) = 3.02054).
An exhaustive dynamic program (`exact_dp.c`) shows the maximum in dimension d = 1, 2, 3, 4 is exactly 3, 9, 27, 82.

## Direct proof of the lifting step

Give every parity class (point mod 2) a rank such that

> (P) whenever x != z in S and y in S satisfy x + z = 2y, the class of y has strictly lower rank than the common class of x and z.

(Two points with a mid-point are congruent mod 2. If x = c + 2u and z = c + 2u', every y with 2y = x + z lies in class c + u + u',
and every point of that class is such a y. So (P) is a finite condition on classes.)

Let h(s) be the rank of the class of s and, for fixed n and R, let T = { (s_1, ..., s_n) in S^n : h(s_1) + ... + h(s_n) = R }, a
subset of Z_4^(dn). If x, y, z in T satisfy x + z = 2y, then block by block x_i + z_i = 2 y_i. If x_i = z_i then y_i is in the same
class and h(y_i) = h(x_i). If x_i != z_i then h(y_i) < h(x_i) by (P). The sums of h over x and over y are both R, so x_i = z_i for
every i, hence x = z. So T contains no three distinct points in progression. The rank sum takes at most n 2^d values, so some T
has at least |S|^n / (n 2^d) points.

The statement is about the growth rate. Counting the largest T exactly, the lifted set overtakes 3^N only at dimension N of
about 1,600 to 1,800 for the 82-point set (depending on the ranking) and about 940 for the 2,290-point set (a little earlier for the 2,294-point set). The conjecture
fails because the growth rate lim r_3(Z_4^n)^(1/n) is a supremum.

## Why 3 looked like a barrier

A set with (P) is the same thing as a linear order on the 2^d parity classes plus, for each class c, a set C_c in F_2^d such
that c + u + u' lies below c for all distinct u, u' in C_c. If every C_c is an affine subspace, the total is at most 3^d
(polynomial method: the indicators of the flats c + span are linearly independent polynomials, so at most C(d,0)+...+C(d,k)
classes have codimension at most k). This extends Theorem 3.17 of Elsholtz and Pach (3.18 in the journal version), the same bound for progression-free sets. Every gain over 3^d comes from
a class that is not affine. The 82-point set has exactly one: five points forming a Sidon set in F_2^4, where a subspace
would give four.

## Files

| File | What it is |
| --- | --- |
| `check82.py` | Standalone check of the 82-point set: property (P), reducibility, and a brute-force search for progressions in a lifted set in Z_4^8. Plain Python, under a second. |
| `check_reducible.py` | From-scratch reducibility check for any of the JSON files, ignoring the stored order. `python3 check_reducible.py z4_6_754.json` |
| `brute_force_lift.py` | Brute-force progression search (with mod-4 wrap-around) in lifted sets, with a random control. `python3 brute_force_lift.py z4_4_82.json 3` (needs numpy) |
| `exact_dp.c` | Exhaustive DP giving the exact maxima 3, 9, 27, 82 for d = 1..4. `gcc -O2 -o exact_dp exact_dp.c && ./exact_dp 4` |
| `z4_4_82.json`, `z4_5_247.json`, `z4_6_754.json`, `z4_7_2290.json`, `z4_7_2294.json` | The point sets. Key `removal_order` lists points as digit lists, highest class first. |

## Other moduli (same search, checked less carefully against the literature)

The folder `other_moduli/` has non-mid-point reducible sets for other m. Each passes `check_reducible.py`. The comparison
column is the best published rate I am aware of; I have checked the literature for these less thoroughly than for m = 4.

| Group | Points | Rate | Compared with |
| --- | --- | --- | --- |
| Z_8^2 | 27 | 5.196 | 5 = (m+2)/2, Elsholtz-Pach |
| Z_12^2 | 56 | 7.483 | 7 = (m+2)/2, Elsholtz-Pach |
| Z_16^2 | 91 | 9.539 | 9 = (m+2)/2, Elsholtz-Pach |
| Z_5^3 | 36 | 3.302 | not new: 36-point sets are known (C. Elsholtz, private communication); the published figure I had was 35 |
| Z_15^2 | 77 | 8.774 | about 8.1 = sqrt(7/24) * 15, Elsholtz-Proske-Sauermann |
| Z_30^2 | 308 | 17.54 | about 16.2 = sqrt(7/24) * 30; this is the 77-point set mod 15 with all four lifts |
| Z_7^3 | 85 | 4.397 | 4 = (m+1)/2, Elsholtz-Pach |

## Contact

Ewoud Storm van 's Gravesande
