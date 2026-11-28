# Convert a reducible point set (repo JSON, m divisible by 4) to a zmc init file: cousin classes in a valid removal order (top first).
import sys, json, itertools
D=json.load(open(sys.argv[1])); m=D["q"]; d=D["d"]; h=m//4; Q=1<<d
S=set(tuple(p) for p in D["removal_order"])
def cl(p): return tuple(c%(2*h) for c in p)
def idof(c):
    lam=0
    for i in range(d-1,-1,-1): lam=lam*h+c[i]%h
    return lam*Q+sum(1<<i for i in range(d) if c[i]>=h)
order=[]; cur=set(S)
while cur:
    mids=set()
    L=list(cur)
    for i,x in enumerate(L):
        for z in L[i+1:]:
            s=tuple((a+b)%m for a,b in zip(x,z))
            if any(c&1 for c in s): continue
            mids.add(tuple(c//2%(2*h) for c in s))      # the class of all mid-points
    free=sorted(set(cl(p) for p in cur)-mids)
    assert free, "not reducible"
    for c in free:
        pts=[p for p in cur if cl(p)==c]; order.append((c,pts)); cur-=set(pts)
with open(sys.argv[2],'w') as f:
    f.write(f"{m} {d} {len(S)}\n")
    for c,pts in order: f.write(f"{idof(c)} {len(pts)}: "+' '.join(','.join(map(str,p)) for p in pts)+'\n')
print("wrote",sys.argv[2],len(S),"points in",len(order),"classes")
