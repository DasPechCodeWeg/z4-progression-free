# Standalone check of the 82-point set S in Z_4^4 (digits written as strings).
# (1) S is non-mid-point reducible in the sense of Elsholtz-Proske-Sauermann (arXiv:2401.12802, Def. 2.1/2.3).
# (2) Height certificate: h is constant on parity classes and h(y) < h(x) = h(z) whenever x != z in S, y in S, x + z = 2y (mod 4).
# (3) Brute force: all words of two points of S with a fixed height sum form a set in Z_4^8 with no three distinct x,y,z, x+z=2y (mod 4).
import itertools
S=[tuple(map(int,w)) for w in """0000 0001 0010 0011 0013 0032 0100 0101 0103 0110 0111 0123 0133 0200 0202 0203 0210 0213 0220 0222 0232 0233 0332 1000 1001 1002 1010 1011 1020 1022 1023 1031 1100 1101 1102 1110 1111 1120 1122 1132 1300 1302 1310 1313 1320 1322 1323 1332 2010 2013 2023 2032 2033 2110 2122 2123 2202 2210 2211 2213 2220 2221 2222 2232 2313 2323 2331 2332 3100 3102 3120 3122 3200 3202 3213 3220 3222 3233 3300 3302 3320 3322""".split()]
RANK={'1010': 0, '1111': 1, '1101': 2, '1001': 3, '0100': 4, '0001': 5, '1110': 6, '0111': 7, '0110': 8, '1011': 9, '0101': 10, '0010': 11, '1000': 12, '0011': 13, '0000': 14, '1100': 15}
assert len(set(S))==82 and all(0<=c<4 for p in S for c in p)
h={p: RANK[''.join(str(c%2) for c in p)] for p in S}
def mid(x,y,z): return all((a+c-2*b)%4==0 for a,b,c in zip(x,y,z))
# (2)
for x,z in itertools.combinations(S,2):
    for y in S:
        if mid(x,y,z): assert h[x]==h[z] and h[y]<h[x], (x,y,z)
print("height certificate holds for all", len(S), "points")
# (1) greedy peeling, independent of h
T=set(S)
while T:
    free=[y for y in T if not any(mid(x,y,z) for x,z in itertools.combinations(T,2))]
    assert free; T-=set(free)
print("S is non-mid-point reducible")
# (3)
words=[(a,b) for a in S for b in S]
from collections import Counter
lvl=Counter(h[a]+h[b] for a,b in words).most_common(1)[0][0]
W=[a+b for a,b in words if h[a]+h[b]==lvl]; Wset=set(W); bad=0
for y in W:
    for x in W:
        z=tuple((2*b-a)%4 for a,b in zip(x,y))
        if z!=x and z in Wset: bad+=1
print("level",lvl,": |T| =",len(W),"points in Z_4^8, progressions found:",bad)
