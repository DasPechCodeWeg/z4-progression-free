# Product of two zmc solutions (same m) as a zmc solution file for dimension d1+d2.
# Order: classes sorted by 3^height1 + 3^height2 (descending); this makes the product reducible (see the lifting proof).
import sys
def load(fn):
    L=open(fn).read().strip().split('\n'); m,d,tot=map(int,L[0].split()); cls=[]
    for line in L[1:]:
        head,_,rest=line.partition(':'); pts=[tuple(map(int,t.split(','))) for t in rest.split()]
        cls.append(pts)
    return m,d,tot,cls           # classes top first (empty classes included)
m,d1,t1,A=load(sys.argv[1]); m2,d2,t2,B=load(sys.argv[2]); assert m==m2
h=m//4; d=d1+d2; Q=1<<d
A=[a for a in A if a]; B=[b for b in B if b]
def idof(c):
    lam=0
    for i in range(d-1,-1,-1): lam=lam*h+c[i]%h
    t=sum(1<<i for i in range(d) if c[i]>=h); return lam*Q+t
prod=[]
for i,a in enumerate(A):
    for j,b in enumerate(B):
        H=3**(len(A)-1-i)+3**(len(B)-1-j)
        pts=[p+q for p in a for q in b]
        cid=idof(tuple(x%(2*h) for x in pts[0]))
        prod.append((H,cid,pts))
prod.sort(key=lambda t:-t[0])
with open(sys.argv[3],'w') as f:
    f.write(f"{m} {d} {t1*t2}\n")
    for H,cid,pts in prod:
        f.write(f"{cid} {len(pts)}: "+' '.join(','.join(map(str,p)) for p in pts)+'\n')
print("wrote",sys.argv[3],t1*t2)
