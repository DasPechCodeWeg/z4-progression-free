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

## Structured clique evaluation: `ord4.c` (dimension 8)

`ord2.c` and `ord3.c` compute clique numbers by branch and bound on the whole Cayley graph, which is too slow on 256 vertices.
`ord4.c` is again annealing on the order of all 2^d classes (no symmetry assumed), with a structured lower bound for each class:

1. take a subspace W inside A_c + {0}, starting from the stabiliser of the clique this class had before the move;
2. pass to a smaller subspace W' inside W (a few dimensions down, preferring those with many cosets v + W' inside A_c);
3. solve the clique problem exactly, with a node limit, in the quotient by W'. The clique is C = W' + S.

Every clique that is kept is checked against A_c, so the output is a valid set whatever the heuristic does. The objective is
a lower bound that tightens during the run (periodic sweeps re-evaluate all classes with random restarts). The program reads
a full solution as a starting point, and **starting from the product (best set in dimension d-1) x {0,1,2} is much better than
a cold start**.

```
gcc -O2 -march=native -DD=8 -o ord4_8 ord4.c -lm
python3 mkprod.py ../z4_7_2297.json prod8.txt        # product start for d = 8 from a d = 7 set
./ord4_8 2400 22 0.45 out.txt prod8.txt              # seconds seed T0 outfile [start]
python3 sol2json.py out.txt set.json                 # checks property (P) and writes the point set
../fastcheck set.json                                # independent check
python3 boosttypes.py out.txt                        # which classes are not affine, and of what shape
```

Runs on a small cloud machine (two cores shared by three jobs):

| d | Points | Run |
| --- | --- | --- |
| 6 | 754 | under a minute, cold start |
| 7 | 2283 | 4 minutes, cold start |
| 7 | 2292, 2292, 2292, 2294 | 7 minutes each from the product 754 x 3, four seeds |
| 7 | 2297, 2297 | 20 minutes each from the product 754 x 3, two seeds |
| 8 | 6909 | 30 minutes, cold start |
| 8 | 6941 | 40 minutes from the product 2294 x 3 |
| 8 | 6938 | 45 minutes from the product 2297 x 3 |

## Exact value in dimension 5: `../exact_orbit.c`

G(X) = max over c in X of w(X + c) + G(X \ c), memoised on a canonical form of X under the affine group of F_2^d
(lexicographically best image over all affine frames, by backtracking). `gcc -O2 -DD=5 -o eo5 ../exact_orbit.c && ./eo5`.
`-DD=4 -DSELFTEST` compares with the plain DP on all 65536 subsets.

## Moduli divisible by 4: `zmc.c` and `zmx.c`

Classes are the residues mod m/2; each class holds up to 2^d points (top-level README). `zmc.c` anneals over (order of the
classes, a mask per class) and decodes greedily from the top: a class gets the largest set that is compatible with everything
above it and lies inside its mask. Without masks the greedy decoder reached only 26 in Z_8^2 and 138 in Z_8^3 in short runs; with them every
reducible set is reachable. `zmx.c` anneals over (order, set of classes allowed to be non-empty) and computes the best point
set for that choice exactly: one maximum independent set per parity class. It is about 100 times slower per move and is useful
for polishing (it found nothing above 145 in Z_8^3 and nothing above 91 in Z_16^2 from the sets in `other_moduli/`).

```
gcc -O2 -march=native -o zmc zmc.c -lm
./zmc 8 3 600 2 1.0 out.txt                          # m d seconds seed T0 outfile [start]
python3 zm2json.py out.txt set.json && ../fastcheck set.json
python3 mkprod_zm.py a.txt b.txt prod.txt            # product of two solutions as a start in dimension d1 + d2
python3 json2zm.py set.json start.txt                # any reducible JSON (m divisible by 4) as a start
gcc -O2 -march=native -o zmx zmx.c -lm && ./zmx 8 3 120 2 0.15 out2.txt out.txt
```

`exact_z8.cpp` is an unfinished exact search for Z_8^d (memoised search over class orders): it returns 5 for d = 1 and does
not finish for d = 2 without symmetry reduction.

`cpsat_red.py` states the problem for the CP-SAT solver of OR-tools. It proves the maximum in tiny cases (9 in Z_4^2, 5 in
Z_8^1, 10 in Z_5^2) and gives no useful upper bound beyond that.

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
classes are the residues mod m/2 and pairs from different classes interact, so the classes no longer decouple one by one;
`zmc.c` and `zmx.c` above handle that case.

Moduli m = 2m' with m' odd need no new search: Z_m^d = Z_2^d x Z_m'^d, two points have a mid-point only if their Z_2^d parts
agree, and then every Z_2^d part occurs as a mid-point. Hence the largest reducible set in Z_m^d is exactly 2^d times the
largest one in Z_m'^d (take all 2^d lifts of a best set mod m'). Example: `other_moduli/z15_2_77.json` lifts to
`other_moduli/z30_2_308.json`, rate 308^(1/2) = 17.54 in Z_30 (compare (m+2)/2 = 16 and sqrt(7/24) * 30 = 16.2).
