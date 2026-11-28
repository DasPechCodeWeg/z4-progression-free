# Exact / anytime search for the largest non-mid-point reducible subset of Z_m^d with CP-SAT (OR-tools).
# Model: x_p in {0,1} for every point; an integer rank for every cousin class (coset of the 2-torsion subgroup; 2y = 2y').
# For all distinct x,z with x+z even and every class T of mid-points of {x,z}:
#     x in S and z in S and T nonempty   =>   rank[T] < rank[class x]  or  rank[T] < rank[class z].
# (Remove classes from the highest rank down: a mid-point class goes after at least one of the two end-points.)
# usage: python3 cpsat_red.py m d seconds [hint.json] [out.json] [workers]
import sys, json, itertools, time
from ortools.sat.python import cp_model

m, d, secs = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
hint = sys.argv[4] if len(sys.argv) > 4 and sys.argv[4] != '-' else None
out = sys.argv[5] if len(sys.argv) > 5 else None
workers = int(sys.argv[6]) if len(sys.argv) > 6 else 2

pts = list(itertools.product(range(m), repeat=d))
idx = {p: i for i, p in enumerate(pts)}
def cls_of(p):                       # canonical name of the cousin class: 2p (as a tuple) identifies it
    return tuple(2 * c % m for c in p)
classes = sorted(set(cls_of(p) for p in pts))
cid = {c: i for i, c in enumerate(classes)}
members = {i: [] for i in range(len(classes))}
for p in pts: members[cid[cls_of(p)]].append(idx[p])
pc = [cid[cls_of(p)] for p in pts]
nc = len(classes)

M = cp_model.CpModel()
x = [M.NewBoolVar(f"x{i}") for i in range(len(pts))]
rank = [M.NewIntVar(0, nc - 1, f"r{i}") for i in range(nc)]
ne = [M.NewBoolVar(f"ne{i}") for i in range(nc)]
for i in range(nc):
    for p in members[i]: M.AddImplication(x[p], ne[i])
    M.AddBoolOr([x[p] for p in members[i]]).OnlyEnforceIf(ne[i])
lt = {}
def LT(a, b):                        # literal: rank[a] < rank[b]
    if (a, b) not in lt:
        v = M.NewBoolVar(f"lt{a}_{b}")
        M.Add(rank[a] + 1 <= rank[b]).OnlyEnforceIf(v)
        M.Add(rank[a] >= rank[b]).OnlyEnforceIf(v.Not())
        lt[(a, b)] = v
    return lt[(a, b)]
ncl = 0
for i, p in enumerate(pts):
    for j in range(i + 1, len(pts)):
        q = pts[j]
        s = tuple((a + b) % m for a, b in zip(p, q))
        if m % 2 == 0 and any(c & 1 for c in s): continue
        # the mid-points y (2y = s) form exactly one cousin class: its name is s itself
        t = cid[s] if m % 2 == 0 else cid[tuple(c for c in s)]
        a, b = pc[i], pc[j]
        lits = [x[i].Not(), x[j].Not(), ne[t].Not(), LT(t, a)]
        if b != a: lits.append(LT(t, b))
        M.AddBoolOr(lits); ncl += 1
M.Maximize(sum(x))
if hint:
    H = json.load(open(hint)); S = set(tuple(p) for p in H["removal_order"])
    for i, p in enumerate(pts): M.AddHint(x[i], 1 if p in S else 0)
print(f"Z_{m}^{d}: {len(pts)} points, {nc} cousin classes, {ncl} clauses, {len(lt)} order literals", flush=True)

class CB(cp_model.CpSolverSolutionCallback):
    def __init__(self): super().__init__(); self.t0 = time.time(); self.best = 0
    def on_solution_callback(self):
        v = int(self.ObjectiveValue())
        if v > self.best:
            self.best = v; print(f"  {v} points  (bound {self.BestObjectiveBound():.0f}, {time.time()-self.t0:.0f}s)", flush=True)
            if out:
                sol = [(self.Value(rank[pc[i]]), list(pts[i])) for i in range(len(pts)) if self.Value(x[i])]
                sol.sort(key=lambda t: -t[0])
                json.dump({"q": m, "d": d, "removal_order": [p for _, p in sol]}, open(out, 'w'))
solver = cp_model.CpSolver(); solver.parameters.max_time_in_seconds = secs; solver.parameters.num_workers = workers
st = solver.Solve(M, CB())
print(f"Z_{m}^{d}: status {solver.StatusName(st)}, best {int(solver.ObjectiveValue())}, upper bound {solver.BestObjectiveBound():.0f}, {solver.WallTime():.1f}s")
