# Progression-free sets in Z_4^n larger than 3^n

**Claim.** There are subsets of Z_4^n with no three distinct points x, y, z satisfying x + z = 2y (mod 4) of size at least
3.0211^(n - o(n)). This contradicts the conjecture r_3(Z_4^n) = (3 - o(1))^n of Elsholtz and Pach
(*Caps and progression-free sets in Z_m^n*, Des. Codes Cryptogr. 88 (2020); Conjecture 3.10 in the journal version, 3.9 in arXiv:1903.08266).

**Status (28 November 2026).** Found by an AI-assisted computer search (Claude) run by Ewoud Storm van 's Gravesande.
Checked by several independent scripts.

**Not a first.** After I wrote to the authors, I learned that the failure of the conjecture, and an 82-point example in
dimension 4, have been known to them since 2023. I do not know a published reference for it. What may still be useful here:
the larger sets in dimensions 5 to 8, the proofs that 82 and 247 are the exact maxima in dimensions 4 and 5, the fast
searches (see `search/`), and the sets for other moduli (in particular 145 points in Z_8^3).

## The witness

`z4_4_82.json` holds 82 points of Z_4^4 that are *non-mid-point reducible* in the sense of Elsholtz, Proske and Sauermann
(arXiv:2401.12802, Definitions 2.1 and 2.3): the set can be emptied by repeatedly deleting a point y for which no two distinct
remaining points x, z satisfy x + z = 2y. Their Proposition 2.4 turns such a set S in Z_m^d into progression-free subsets of
Z_m^n of size |S|^(n/d - O(log n)). Here 82^(1/4) = 3.0092 > 3. (That preprint was later merged into arXiv:2406.12290, which no
longer contains the proposition, so the direct proof below is the one to rely on.)

Larger sets:

| Group | Points | Rate (rounded down) | Status |
| --- | --- | --- | --- |
| Z_4^4 | 82 | 3.00921 | exact maximum (`exact_dp.c`, all subsets of classes) |
| Z_4^5 | 247 | 3.00981 | exact maximum (`exact_orbit.c`, see below) |
| Z_4^6 | 754 | 3.01690 | lower bound; every long run ends on 753 or 754 |
| Z_4^7 | 2297 | 3.02110 | lower bound (`z4_7_2297.json`; two independent runs ended on 2297) |
| Z_4^8 | 6941 | 3.02118 | lower bound (`z4_8_6941.json`) |

The maximum in dimension d = 1, 2, 3 is 3, 9, 27.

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

## The lifting step for any modulus m

The proof above uses the parity classes of Z_4. The same argument works for every m, with one change.

Call y and y' *cousins* if 2y = 2y'. Cousins are mid-points of exactly the same pairs. So when one point of a cousin class
can be deleted, its remaining cousins can be deleted right after it (they are non-mid-points of the same set, and the rest of
the deletion order stays valid because the set has only become smaller). Hence in a reducible set S the deletions can be done
cousin class by cousin class. Number the classes K_1, K_2, ... in the order of deletion and put t(s) = j for s in K_j.

*If x != z and y in S satisfy x + z = 2y, then min(t(x), t(z)) < t(y).* Indeed x is not a cousin of y (2x = 2y = x + z would
give x = z), and neither is z; and when the class of y is deleted, x and z are not both still present.

Put w(s) = 3^(-t(s)). Then w(x) + w(z) > 2 w(y) in that situation, because the larger of w(x), w(z) is at least 3 w(y).
If x = z and 2y = 2x, then y is a cousin of x and w(x) + w(z) = 2 w(y).

Let N = |S|, let n be a multiple of N, and let T be the set of all (s_1, ..., s_n) in S^n in which every element of S occurs
exactly n/N times, a subset of Z_m^(dn). The sum of w over the n blocks is the same for every element of T. If x, y, z in T
satisfy x + z = 2y, then block by block x_i + z_i = 2 y_i and w(x_i) + w(z_i) >= 2 w(y_i), with equality only if x_i = z_i.
Summing over i gives equality in every block, so x = z. Hence T has no three distinct points in progression, and
|T| = n! / ((n/N)!)^N >= N^n / (n+1)^N.

## Why 3 looked like a barrier

A set with (P) is the same thing as a linear order on the 2^d parity classes plus, for each class c, a set C_c in F_2^d such
that c + u + u' lies below c for all distinct u, u' in C_c. If every C_c is an affine subspace, the total is at most 3^d
(polynomial method: the indicators of the flats c + span are linearly independent polynomials, so at most C(d,0)+...+C(d,k)
classes have codimension at most k). This extends Theorem 3.17 of Elsholtz and Pach (3.18 in the journal version), the same bound for progression-free sets. Every gain over 3^d comes from
a class that is not affine. The 82-point set has exactly one class that has to be non-affine: five points forming a Sidon
set in F_2^4, where a subspace would give four. (As stored, two of its 8-point classes are not subspaces either, but a
subspace of the same size fits in both.)

## Where the gain comes from

Look at a class c from above: let D be the set of directions c + a for the classes a ranked above c. The class can hold
alpha points, where alpha is the largest set in F_2^d no two of whose points differ by an element of D. If D is empty,
alpha = 2^d. If D is not empty and no odd number of elements of D sums to zero, alpha = 2^(d-1). In the 82-point set the sixth
class has D = five vectors of F_2^4 that sum to zero, any four of them independent. The graph on F_2^4 with these five
differences is the folded 5-cube (the Clebsch graph), whose largest independent set has 5 points, where a subspace gives 4.

The classes of size 44 (d = 7) and 88 (d = 8) are the next case: modulo a subspace, D consists of seven vectors of F_2^6 that
sum to zero, any six independent (the folded 7-cube). Its largest independent set has 22 points, where a subspace gives 16.
In coordinates in which the seven vectors are the six vectors of weight 5 and the all-ones vector, the 22 points are the ball
of radius 2. (In the same way the folded (2r+1)-cube has an independent set of (4^r - C(2r,r))/2 points: 5, 22, 93, ...)

Among the classes whose size is not a power of two, 23 of 29 in the 2297-point set and 57 of 67 in the 6941-point set are
"5 points of F_2^4 times a subspace". The other shapes are 6 points of F_2^5 (a ball of radius 1), the 22 above, and sets of
9, 10 and 11 points spanning 5, 6 and 7 dimensions. `search/boosttypes.py` prints this breakdown for a solution file.
(Some classes of power-of-two size also carry a stored clique that is not a subspace; I have not checked whether a subspace
of the same size would always do there.)

## Dimension 5 is exact

For a set X of parity classes let G(X) = max over c in X of [ w(X + c) + G(X \ c) ], where w(Y) is the largest C containing 0
with all sums of two distinct elements of C in Y. The maximum size of a reducible set in Z_4^d is G(F_2^d). G is invariant
under affine maps of F_2^d, so `exact_orbit.c` memoises it on a canonical form of X under the affine group. For d = 5 it visits
381 non-empty classes of subsets; with the empty set that is 382, the number of affine classes of Boolean functions of 5
variables (OEIS A000214). Compiled for d = 3 and d = 4 with `-DSELFTEST` it agrees with the plain DP on every subset.
Result: **the maximum in Z_4^5 is 247** (half a minute). d = 6 has 15,768,919 classes and is out of reach for this code.

## Moduli divisible by 4

Write h = m/4. Two points are cousins when they agree mod m/2, and a point is x = c + 2h u with c in [0, 2h)^d and u in F_2^d.
For x = (c, u) and z = (c', u') with c = c' mod 2, the mid-points are exactly the points of the class whose i-th coordinate is
(c_i + c'_i)/2 + h (u_i + u'_i) mod 2h. Reducible means: some order on the classes makes every such target class either empty
or ranked strictly below the higher of the two classes. Unlike m = 4 the classes do not decouple one by one, but they do
decouple by parity: for a fixed order and a fixed set of classes that may be non-empty, the best choice is a maximum
independent set in a conflict graph on the points of each parity class. `search/zmc.c` (fast greedy decoding) and
`search/zmx.c` (exact decoding) search over the orders. For m = 8 this gave 145 points in Z_8^3.

## Files

| File | What it is |
| --- | --- |
| `check82.py` | Standalone check of the 82-point set: property (P), reducibility, and a brute-force search for progressions in a lifted set in Z_4^8. Plain Python, under a second. |
| `check_reducible.py` | From-scratch reducibility check for any of the JSON files, ignoring the stored order. `python3 check_reducible.py z4_6_754.json` |
| `brute_force_lift.py` | Brute-force progression search (with mod-4 wrap-around) in lifted sets, with a random control. `python3 brute_force_lift.py z4_4_82.json 3` (needs numpy) |
| `exact_dp.c` | Exhaustive DP giving the exact maxima 3, 9, 27, 82 for d = 1..4. `gcc -O2 -o exact_dp exact_dp.c && ./exact_dp 4` |
| `exact_orbit.c` | DP over affine classes of subsets: exact maximum 247 for d = 5. `gcc -O2 -DD=5 -o eo5 exact_orbit.c && ./eo5` |
| `fastcheck.c` | A second from-scratch reducibility check (counting method, any modulus), fast enough for the big sets. `gcc -O2 -o fastcheck fastcheck.c -lm && ./fastcheck z4_8_6941.json` |
| `z4_4_82.json`, `z4_5_247.json`, `z4_6_754.json`, `z4_7_2290.json`, `z4_7_2294.json`, `z4_7_2297.json`, `z4_8_6941.json` | The point sets. Key `removal_order` lists points as digit lists, highest class first. |

## Other moduli (same search, checked less carefully against the literature)

The folder `other_moduli/` has non-mid-point reducible sets for other m. Each passes `check_reducible.py` and `fastcheck.c`. The comparison
column is the best published rate I am aware of; I have checked the literature for these less thoroughly than for m = 4.

| Group | Points | Rate | Compared with |
| --- | --- | --- | --- |
| Z_8^2 | 27 | 5.196 | 5 = (m+2)/2, Elsholtz-Pach; also Petrov-Pohoata, arXiv:1805.05549, Theorem 6.1 |
| Z_8^3 | 145 | 5.253 | 5; three more runs from random starts also ended on 145 |
| Z_8^4 | 751 | 5.234 | 5; lower rate than the Z_8^3 set (that would need 762 points) |
| Z_12^2 | 56 | 7.483 | 7 = (m+2)/2, Elsholtz-Pach |
| Z_16^2 | 91 | 9.539 | 9 = (m+2)/2, Elsholtz-Pach |
| Z_32^2 | 309 | 17.57 | 17 = (m+2)/2; about 17.3 = sqrt(7/24) * 32. One ten-minute run of `zmc.c`, certainly not the best possible |
| Z_5^3 | 36 | 3.302 | not new: 36-point sets are known (C. Elsholtz, private communication); the published figure I had was 35 |
| Z_15^2 | 77 | 8.774 | about 8.1 = sqrt(7/24) * 15, Elsholtz-Proske-Sauermann |
| Z_30^2 | 308 | 17.54 | about 16.2 = sqrt(7/24) * 30; this is the 77-point set mod 15 with all four lifts |
| Z_7^3 | 85 | 4.397 | 4 = (m+1)/2, Elsholtz-Pach |

## Contact

Ewoud Storm van 's Gravesande
