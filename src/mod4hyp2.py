# Mod 4 test for the dual-hyperoval branch (generalised from arcs-pg2-16/mod4hyp.py).
# Directions D in B have v_D = w_D + e_{g_D}, w_D from the list W (constant mod 2); mod 4, w_D = eps_D 1 + 2 1_{S_D}.
# Directions outside B have v_D = e_{g_D}. With point sums S0, S1 = S0 + 16 and n(Q) in {0, 2} (dual hyperoval):
#   a + 2 m(Q) + n(Q) = S0 (mod 4), m(Q) = #{D in B : c_D(Q) in S_D}, a = #{D : eps_D = 1},
# so m = (S0 - a)/2 + n/2 (mod 2) is h or 1 + h, h = n/2. m lies in the F2-span of the ridge functions of the sets
# S_D (all allowed S for every direction in B); if neither h nor 1 + h does, the class is impossible.
# usage: mod4hyp2.py Wfile S0 ext1,ext2,... reps
import sys
import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from gf16 import MUL
W=[tuple(map(int,l.split()[:16])) for l in open(sys.argv[1])]; S0=int(sys.argv[2])
ext=set(int(x) for x in sys.argv[3].split(',')); reps=sys.argv[4]
sets=set()
for w in W:
    r=[x%4 for x in w]
    if all(x==1 for x in r): continue
    assert all(x in (0,2) for x in r), w
    S=tuple(c for c in range(16) if r[c]==2)
    if S: sets.add(S)
assert S0%2==1
def cidx(d,x,y): return x if d==16 else (y^MUL[d][x])
def ridge(d,S):
    v=0
    for x in range(16):
        for y in range(16):
            if cidx(d,x,y) in S: v|=1<<(16*x+y)
    return v
gens=[ridge(d,S) for d in range(17) if d not in ext for S in sets]+[(1<<256)-1]
basis={}
def reduce(v):
    while v:
        p=v.bit_length()-1
        if p in basis: v^=basis[p]
        else: return v
    return 0
for g in gens:
    v=reduce(g)
    if v: basis[v.bit_length()-1]=v
print("ext",sorted(ext),"sets per direction",len(sets),"sizes",sorted(set(len(s) for s in sets)),"span dim (with constant)",len(basis))
surv=[]; total=0
for line in open(reps):
    g=list(map(int,line.split())); total+=1
    n=[0]*256
    for d in range(17):
        for x in range(16):
            for y in range(16):
                if cidx(d,x,y)==g[d]: n[16*x+y]+=1
    assert set(n)<={0,2}
    h=sum(1<<q for q in range(256) if n[q]==2)
    if reduce(h)==0: surv.append(total-1)
print("dual hyperoval representatives",total,"surviving the mod 4 test",len(surv),surv[:20])
