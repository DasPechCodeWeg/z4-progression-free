# order file (total; classes lowest..highest) -> explicit Z_4^d seed with removal order (highest class first), cliques recomputed exactly
import sys, json, itertools, networkx as nx
L=open(sys.argv[1]).read().split('\n'); order=list(map(int,L[1].split())); n=len(order); d=n.bit_length()-1
rk={p:i for i,p in enumerate(order)}; pts=[]; sizes=[]
for p in reversed(order):
    A=[e for e in range(1,n) if rk[p^e]<rk[p]]; As=set(A); G=nx.Graph(); G.add_nodes_from(A)
    G.add_edges_from((a,b) for a,b in itertools.combinations(A,2) if a^b in As)
    C=[0]+(sorted(nx.max_weight_clique(G,weight=None)[0]) if A else [])
    sizes.append(len(C))
    for u in C: pts.append([((p>>i)&1)+2*((u>>i)&1) for i in range(d)])
json.dump({"q":4,"d":d,"removal_order":pts,"class_order_low_to_high":order,"class_sizes_high_to_low":sizes},open(sys.argv[2],'w'))
print(sys.argv[1],'d',d,'points',len(pts),'rate',len(pts)**(1/d))
