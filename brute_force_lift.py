# Direct brute-force test, with honest mod-4 wrap-around, that the lifted sets are 3-AP-free in Z_4^(d*n):
# T = all words (s_1..s_n) of seed points with a fixed sum of class ranks.  Forbidden: distinct x,z in T and y in T with x+z = 2y (mod 4).
import sys, json, numpy as np
D=json.load(open(sys.argv[1])); n=int(sys.argv[2]); d=D["d"]; pts=np.array(D["removal_order"],dtype=np.int64)
order=D["class_order_low_to_high"]; rk={p:i for i,p in enumerate(order)}
cls=[sum((int(c)&1)<<i for i,c in enumerate(p)) for p in pts]; r=np.array([rk[c] for c in cls])
N=len(pts); dn=d*n
def pack(A): # A: (k,dn) digits 0..3 -> int
    return (A.astype(np.int64)*(4**np.arange(A.shape[1],dtype=np.int64))).sum(axis=1)
# all words
idx=np.stack(np.meshgrid(*[np.arange(N)]*n,indexing='ij'),-1).reshape(-1,n)
rs=r[idx].sum(axis=1); vals,cnt=np.unique(rs,return_counts=True); R=vals[cnt.argmax()] if len(sys.argv)<4 else int(sys.argv[3])
def words(sel): return np.concatenate([pts[sel[:,j]] for j in range(n)],axis=1)
def count_aps(W):
    P=pack(W); table=np.zeros(4**dn,dtype=bool); table[P]=True; bad=0
    for y in W:
        Z=(2*y[None,:]-W)%4            # wrap-around mod 4
        zp=pack(Z); hit=table[zp]&(zp!=P)   # z in T and z != x  (then x,y,z are three distinct points)
        bad+=int(hit.sum())
    return bad
T=words(idx[rs==R]); print(f"seed |S|={N} in Z_4^{d}; n={n}; ambient Z_4^{dn}; level R={R}: |T|={len(T)}; 3-APs found: {count_aps(T)}")
# positive control: a random subset of S^n of the same size (no level restriction) should contain APs
rng=np.random.default_rng(1); sel=idx[rng.choice(len(idx),size=min(len(T),len(idx)),replace=False)]
print("control (random words of S^n, same size): 3-APs found:",count_aps(words(sel)))
