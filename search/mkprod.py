# Build a product solution file (ord4 dump format) in dimension d+1 from a repo JSON in dimension d:  S x {0,1,2}.
# New coordinate is the top bit.  Class (c,0) gets C x {0,1}, class (c,1) gets C; all (c,1) below all (c,0).
import json,sys
from collections import defaultdict
D=json.load(open(sys.argv[1])); d=D["d"]; order=[]; cls=defaultdict(list)
for p in D["removal_order"]:
    c=sum((x&1)<<i for i,x in enumerate(p)); u=sum(((x>>1)&1)<<i for i,x in enumerate(p))
    if c not in cls: order.append(c)
    cls[c].append(u)
low=order[::-1]; n=1<<d
for c in range(n):
    if c not in cls: low.insert(0,c); cls[c]=[]
o2=[c|n for c in low]+low
tot=3*sum(len(v) for v in cls.values())
with open(sys.argv[2],'w') as f:
    f.write(f"{d+1} {tot}\n"+' '.join(map(str,o2))+'\n')
    for c in o2:
        if c&n: us=cls[c^n]
        else: us=cls[c]+[u|n for u in cls[c]]
        f.write(f"{c} {len(us)}: "+' '.join(map(str,us))+'\n')
print("wrote",sys.argv[2],tot)
