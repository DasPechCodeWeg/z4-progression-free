# Search code

## Method for Z_4^d

A non-mid-point reducible set in Z_4^d is the same thing as

- a linear order on the 2^d parity classes (class = point mod 2), and
- for each class c a set C_c in F_2^d with c + u + u' ranked below c for all distinct u, u' in C_c
  (the points of the class are c + 2u, u in C_c).

All points of one class are mid-points of exactly the same pairs, so the removal can be done class by class; that is why
nothing is lost. For a fixed order the classes decouple: the best C_c is a maximum clique (containing 0) in the Cayley graph
on F_2^d whose connection set is { e != 0 : c + e ranked below c }. So the search space is the set of orders of 2^d classes
(16 objects for d = 4, 128 for d = 7) instead of subsets of 4^d points.

`ord2.c` runs simulated annealing on the order. A move swaps or shifts classes; only the classes between the two positions
change their connection set, and clique numbers are cached by connection set. `exact_dp.c` (top folder) uses the same
decoupling for an exhaustive dynamic program over all sets of classes: G(X) = max over c in X of w(X + c) + G(X \ c), where
w(Y) is the largest C with C + C inside Y.

## Usage

```
gcc -O2 -o ord2 ord2.c -lm
./ord2 d seconds seed T0 > out.txt          # e.g. ./ord2 6 900 1 1.0
CLQLIM=3000 ./ord2 7 1200 1 1.0 > out.txt   # node limit per clique search; values are then lower bounds
python3 ord2json.py out.txt set.json        # recompute cliques exactly and write the point set (needs networkx)
python3 ../check_reducible.py set.json      # independent check
```

## Symmetric variant (faster in dimension 7)

`ord3.c` (with `clq2.h`) searches only orders that are invariant under a group of coordinate permutations: classes in one
orbit share a rank. With the swap of two coordinate pairs, generator `1,0,3,2,4,5,6`, it reached 2290 in dimension 7 after
about one minute and 2294 after 25 to 30 minutes (two runs), and 754 in dimension 6 after 40 seconds.

```
gcc -O2 -o ord3 ord3.c -lm
CLQLIM=3000 ./ord3 7 900 3 0.7 g 1,0,3,2,4,5,6 > out.txt    # d seconds seed T0 g <generators as coordinate permutations>
python3 ord2json.py out.txt set.json                         # same converter; then check_reducible.py
```

## Timings (one core of a small cloud machine)

| d | Points | Time to first reach it |
| --- | --- | --- |
| 4 | 82 | under 0.1 s (and proved optimal by the DP in about a second) |
| 5 | 247 | 1 to 5 s |
| 6 | 754 | 5 to 10 min (751 to 753 within the first minutes) |
| 7 | 2290 | about 17 min in the best of four runs; the other runs stopped at 2280 to 2289 after 40 min |

## General modulus: give the modulus and the dimension

`nmr.c` takes any modulus m >= 2 and any dimension d. It is a plain local search on point sets with an exact reducibility
test, and it produced all the sets in `other_moduli/`. It has none of the Z_4 speed-ups.

```
gcc -O2 -o nmr nmr.c
./nmr 5 3 60 1 > out.txt                 # m d seconds seed [file with starting point indices]
python3 nmr2json.py 5 3 out.txt set.json # then python3 ../check_reducible.py set.json
```

`perm.c` (`./perm m d seconds seed T0`, same output format) is a second general search: it scans a permutation of all points
and adds a point if it is not the mid-point of two points already added, with annealing on the permutation. It is exact on
small cases but so far weaker than `nmr.c` (34 against 36 in Z_5^3).

Why `ord2.c` / `ord3.c` do not generalise directly: they use that in Z_4 all points of one parity class are mid-points of
the same pairs, and that only pairs inside one class have mid-points. For odd m there are no such classes. For m = 8, 16 the
classes are the residues mod m/2 and pairs from different classes interact, so the classes no longer decouple.

Moduli m = 2m' with m' odd need no new search: Z_m^d = Z_2^d x Z_m'^d, two points have a mid-point only if their Z_2^d parts
agree, and then every Z_2^d part occurs as a mid-point. Hence the largest reducible set in Z_m^d is exactly 2^d times the
largest one in Z_m'^d (take all 2^d lifts of a best set mod m'). Example: `other_moduli/z15_2_77.json` lifts to
`other_moduli/z30_2_308.json`, rate 308^(1/2) = 17.54 in Z_30 (compare (m+2)/2 = 16 and sqrt(7/24) * 30 = 16.2).
