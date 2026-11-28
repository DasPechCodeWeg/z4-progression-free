# For every class with a non-power-of-two size: stabiliser V of the clique C, quotient dimension q, |C/V|, and the set
# F = F_2^d/V minus (C+C)/V of "missing" quotient differences; report whether F is a circuit (sums to 0, any |F|-1 independent).
import sys
from collections import Counter
def load(fn):
    L=open(fn).read().split('\n'); d,tot=map(int,L[0].split()); order=list(map(int,L[1].split())); cls={}
    for line in L[2:2+len(order)]:
        h,_,r=line.partition(':'); cls[int(h.split()[0])]=list(map(int,r.split()))
    return d,order,cls
def rank(vs):
    b=[]
    for v in vs:
        for x in b: v=min(v,v^x)
        if v: b.append(v); b.sort(reverse=True)
    return len(b)
def reduce_basis(vs):
    b=[]
    for v in vs:
        for x in b: v=min(v,v^x)
        if v: b.append(v); b.sort(reverse=True)
    return b
def red(b,v):
    for x in b: v=min(v,v^x)
    return v
for fn in sys.argv[1:]:
    d,order,cls=load(fn); res=Counter()
    for c,C in cls.items():
        s=len(C)
        if s&(s-1)==0: continue
        C0=[u^C[0] for u in C]; S=set(C0)
        stab=[v for v in C0 if v and all((u^v) in S for u in C0)]
        B=reduce_basis(stab); k=len(B); q=d-k
        Cq=set(red(B,u) for u in C0)                      # coset representatives
        diff=set(red(B,a^b) for a in Cq for b in Cq)
        allq=set(red(B,v) for v in range(1<<d))
        F=allq-diff
        span=rank(list(Cq))
        circ = (len(F)>0 and rank(list(F))==len(F)-1 and eval('^'.join(map(str,F)))==0)
        res[(s,k,len(Cq),span,len(diff),len(F),circ)]+=1
    print(fn)
    for (s,k,cq,span,nd,nf,circ),n in sorted(res.items()):
        print(f"  size {s:3d} x{n:2d}: stabiliser dim {k}, quotient clique {cq} spanning dim {span} of {d-k}, |C+C| in quotient {nd}, missing {nf}, missing set is a circuit: {circ}")
