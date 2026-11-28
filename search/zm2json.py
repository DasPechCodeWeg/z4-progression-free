# Convert a zmc solution file (points written as explicit coordinates) to the repo JSON; validation is left to the checkers.
import sys, json
L=open(sys.argv[1]).read().strip().split('\n'); m,d,total=map(int,L[0].split()); pts=[]
for line in L[1:]:
    head,_,rest=line.partition(':')
    for tok in rest.split(): pts.append(list(map(int,tok.split(','))))
assert len(pts)==total==len(set(map(tuple,pts))), (len(pts),total)
json.dump({"q":m,"d":d,"removal_order":pts},open(sys.argv[2],'w'))
print(f"wrote {sys.argv[2]}: {total} points in Z_{m}^{d}")
