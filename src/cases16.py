# Orbits of k-subsets of PG(1,16) under PGL(2,16). Points 0..15 = field elements, 16 = infinity.
import sys, itertools
from math import comb
from gf16 import MUL, INV
def mob(a,b,c,d,x):
    # x -> (a x + b)/(c x + d)
    if x==16:
        return 16 if c==0 else MUL[a][INV[c]]
    num=MUL[a][x]^b; den=MUL[c][x]^d
    if den==0: return 16
    return MUL[num][INV[den]]
G=[]
for a,b,c,d in itertools.product(range(16),repeat=4):
    if MUL[a][d]^MUL[b][c]==0: continue
    perm=tuple(mob(a,b,c,d,x) for x in range(17))
    G.append(perm)
G=list(set(G)); assert len(G)==4080, len(G)
for k in map(int,sys.argv[1:]):
    seen=set(); reps=[]
    for s in itertools.combinations(range(17),k):
        if s in seen: continue
        orb=set(tuple(sorted(g[x] for x in s)) for g in G)
        seen|=orb; reps.append((s,len(orb)))
    assert sum(o for _,o in reps)==comb(17,k)
    for s,o in reps: print(k,o,*s)
