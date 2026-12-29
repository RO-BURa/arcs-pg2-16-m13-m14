# PG(2,16) utilities: points, lines, Baer subplane partition via a Singer cycle.
from gf16 import MUL, INV
import itertools
def norm(v):
    for i in range(3):
        if v[i]:
            iv=INV[v[i]]; return tuple(MUL[iv][x] for x in v)
    raise ValueError
PTS=sorted(set(norm(v) for v in itertools.product(range(16),repeat=3) if any(v)))
assert len(PTS)==273
PIDX={p:i for i,p in enumerate(PTS)}
LINES=[]
for l in PTS:
    LINES.append(frozenset(PIDX[p] for p in PTS if (MUL[l[0]][p[0]]^MUL[l[1]][p[1]]^MUL[l[2]][p[2]])==0))
def singer_partition():
    # F16[w]/(w^3 + a w^2 + b w + c) irreducible with primitive class; find w of order 273 modulo scalars
    def pmul(u,v,f):
        r=[0]*5
        for i in range(3):
            for j in range(3): r[i+j]^=MUL[u[i]][v[j]]
        for k in (4,3):
            if r[k]:
                c=r[k]; r[k]=0
                for i in range(3): r[k-3+i]^=MUL[c][f[i]]
        return r[:3]
    for f in itertools.product(range(16),repeat=3):
        if f[0]==0: continue
        # w^3 = f0 + f1 w + f2 w^2  (char 2)
        cur=[1,0,0]; seen=[]
        ok=True
        for i in range(273):
            seen.append(norm(tuple(cur)))
            cur=pmul(cur,[0,1,0],f)
        if len(set(seen))==273:
            # w^273 must be scalar (automatic). Baer classes: i mod 13
            parts=[[PIDX[seen[i]] for i in range(273) if i%13==r] for r in range(13)]
            return parts
    raise RuntimeError
