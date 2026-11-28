import sys, json
m=int(sys.argv[1]); d=int(sys.argv[2]); L=open(sys.argv[3]).read().split('\n'); order=[]
for v in map(int,L[1].split()):
    p=[]; 
    for c in range(d): p.append(v%m); v//=m
    order.append(p)
json.dump({"q":m,"d":d,"removal_order":order},open(sys.argv[4],"w")); print(len(order))
