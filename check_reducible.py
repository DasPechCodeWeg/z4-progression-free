# From-scratch check of the Elsholtz-Proske-Sauermann definition (arXiv:2401.12802, Def. 2.1/2.3), ignoring my removal order:
# y in S is a non-mid-point of S if there are no DISTINCT x,z in S with x+z = 2y (mod m).  S is non-mid-point reducible iff
# repeatedly deleting non-mid-points empties it (greedy is complete because deleting points never creates mid-points).
import sys, json
D=json.load(open(sys.argv[1])); m=D["q"]; S=set(tuple(p) for p in D["removal_order"]); n0=len(S); rounds=0
assert all(0<=c<m for p in S for c in p)
while S:
    mids=set()
    L=list(S)
    for i,x in enumerate(L):
        for z in L[i+1:]:
            s=tuple((a+b)%m for a,b in zip(x,z))
            if any(c%2 for c in s) and m%2==0: continue          # x+z not divisible by 2: no mid-point
            # all y with 2y = s (mod m): for even m two choices per coordinate
            if m%2==0:
                base=[c//2 for c in s]; d=len(s)
                for mask in range(1<<d):
                    y=tuple((base[k]+(m//2 if mask>>k&1 else 0))%m for k in range(d))
                    if y in S: mids.add(y)
            else:
                inv=(m+1)//2; y=tuple(c*inv%m for c in s)
                if y in S: mids.add(y)
    free=S-mids
    if not free: print(sys.argv[1],"NOT reducible; stuck with",len(S)); sys.exit(1)
    S-=free; rounds+=1
print(f"{sys.argv[1]}: |S|={n0} in Z_{m}^{D['d']} is non-mid-point reducible ({rounds} rounds); rate {n0**(1/D['d']):.5f}")
