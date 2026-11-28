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

## General modulus

`perm.c` works for any m: it scans a permutation of all points of Z_m^d and adds a point if it is not the mid-point of two
points already added (the result is reducible, removal in reverse order), with simulated annealing on the permutation.
`./perm m d seconds seed T0`
