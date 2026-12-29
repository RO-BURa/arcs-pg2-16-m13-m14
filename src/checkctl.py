# Check every solution of a control run: BPOINTS (program A) or reconstruct from SOLUTION vectors (program B),
# must be an image of the planted affine set under (x,y) -> (l x + u, l y + v).
import sys
from gf16 import MUL
info,outf=sys.argv[1],sys.argv[2]
I={}
for l in open(info):
    k,*r=l.split(); I[k]=r
t=int(I['N'][2]); N=int(I['N'][0]); S0=int(I['N'][6])
aff=set(tuple(map(int,p.split(','))) for p in I['AFF'])
nsol=0; ok=0
for l in open(outf):
    if not l.startswith("SOLUTION"): continue
    nsol+=1
    vecs={}
    for part in l.split('|')[1:]:
        d,v=part.split(':'); vecs[int(d)]=[int(ch) for ch in v.strip()]
    # reconstruct affine B: points whose excess sum is S0+16
    Bp=set()
    for x in range(16):
        for y in range(16):
            s=sum(vecs[d][x if d==16 else (y^MUL[d][x])] for d in range(17))
            assert s in (S0,S0+16), s
            if s==S0+16: Bp.add((x,y))
    inf=set(int(x) for x in I['INF'])
    assert len(Bp)+len(inf)==N
    for d in range(17):
        for c in range(16):
            k=sum(1 for (x,y) in Bp if (x if d==16 else (y^MUL[d][x]))==c)+(d in inf)
            assert k>=t
    match=any(set((MUL[lam][x]^u,MUL[lam][y]^v) for (x,y) in aff)==Bp for lam in range(1,16) for u in range(16) for v in range(16))
    ok+=match
print(outf,"solutions",nsol,"images of planted set",ok)
