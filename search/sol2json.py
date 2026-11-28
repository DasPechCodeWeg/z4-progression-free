# Convert an ord4 solution file into the repo's JSON format, validating property (P) on the way:
# for every class c and distinct u,u' in C_c the class c+u+u' must be ranked strictly below c.
import sys, json
L = open(sys.argv[1]).read().split('\n')
d, total = map(int, L[0].split())
order = list(map(int, L[1].split()))          # lowest .. highest
n = 1 << d
assert sorted(order) == list(range(n))
rk = {c: i for i, c in enumerate(order)}
cls = {}
for line in L[2:2 + n]:
    head, _, rest = line.partition(':')
    c, w = map(int, head.split())
    us = list(map(int, rest.split()))
    assert len(us) == w == len(set(us))
    cls[c] = us
assert sum(len(v) for v in cls.values()) == total
for c, us in cls.items():
    for a in range(len(us)):
        for b in range(a + 1, len(us)):
            assert rk[c ^ us[a] ^ us[b]] < rk[c], (c, us[a], us[b])
pts = []
for c in order[::-1]:                          # highest class first
    for u in cls[c]:
        pts.append([((c >> i) & 1) + 2 * ((u >> i) & 1) for i in range(d)])
assert len(set(map(tuple, pts))) == total
json.dump({"q": 4, "d": d, "removal_order": pts}, open(sys.argv[2], 'w'))
print(f"wrote {sys.argv[2]}: {total} points in Z_4^{d}, property (P) holds; rate {total ** (1 / d):.6f}")
