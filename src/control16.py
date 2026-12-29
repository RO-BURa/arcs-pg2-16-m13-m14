# Positive control: random minimal t-fold blocking set in PG(2,16); a longest secant becomes L_inf;
# every direction gets the AGL(1,16)-orbit (c -> l c + b) of its true excess vector plus `ndecoy` random decoy orbits.
# usage: control16.py seed t ndecoy prefix   -> prefix.dom, prefix.info (N, E, affine points of B)
import sys, random, itertools
from gf16 import MUL, INV
from pg216 import PTS, LINES, PIDX, norm
seed,t,ndec,pre=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),sys.argv[4]
MODE=sys.argv[5] if len(sys.argv)>5 else 'orbit'
rnd=random.Random(seed)
B=set(range(273)); order=list(range(273)); rnd.shuffle(order)
lines_of=[[i for i,L in enumerate(LINES) if p in L] for p in range(273)]
cnt=[17]*273
for p in order:
    if all(cnt[L]>t for L in lines_of[p]):
        B.remove(p)
        for L in lines_of[p]: cnt[L]-=1
N=len(B); inter=[len(L&B) for L in LINES]; assert min(inter)>=t
E=max(inter)-t; Linf=rnd.choice([i for i in range(273) if inter[i]-t==E])
l=PTS[Linf]
# matrix rows r1,r2,l invertible
def det(M):
    a,b,c=M
    return (MUL[a[0]][MUL[b[1]][c[2]]^MUL[b[2]][c[1]]] ^ MUL[a[1]][MUL[b[0]][c[2]]^MUL[b[2]][c[0]]] ^ MUL[a[2]][MUL[b[0]][c[1]]^MUL[b[1]][c[0]]])
while True:
    r1=tuple(rnd.randrange(16) for _ in range(3)); r2=tuple(rnd.randrange(16) for _ in range(3))
    if det((r1,r2,l)): break
def img(p):
    v=tuple(MUL[r[0]][p[0]]^MUL[r[1]][p[1]]^MUL[r[2]][p[2]] for r in (r1,r2,l))
    return v
aff=set(); inf=set()
for p in B:
    v=img(PTS[p])
    if v[2]==0:
        inf.add(16 if v[0]==0 else MUL[v[1]][INV[v[0]]])
    else:
        iz=INV[v[2]]; aff.add((MUL[v[0]][iz],MUL[v[1]][iz]))
assert len(inf)==E+t and len(aff)==N-E-t
S0=N-17*t
def vec(d):
    cnt=[0]*16
    for (x,y) in aff:
        c = x if d==16 else (y^MUL[d][x]); cnt[c]+=1
    base = t-1 if d in inf else t
    return [k-base for k in cnt]
def orbit(v):
    o=set()
    for lam in range(1,16):
        for b in range(16):
            w=[0]*16
            for c in range(16): w[MUL[lam][c]^b]=v[c]
            o.add(tuple(w))
    return o
def randvec(s,mx):
    while True:
        w=[0]*16
        for _ in range(s): w[rnd.randrange(16)]+=1
        if max(w)<=mx: return w
lines=[]
for d in range(17):
    v=vec(d); assert min(v)>=0 and max(v)<=E
    s=sum(v); assert s==((S0+16-E) if d in inf else (S0-E))
    if MODE=='orbit':
        dom=set(orbit(v))
        for _ in range(ndec): dom|=orbit(randvec(s,E))
    else:  # 'sub': true vector, ndec other elements of its orbit, ndec random vectors (no closure; use NORM=none)
        O=sorted(orbit(v)); dom={tuple(v)}|set(rnd.sample(O,min(ndec,len(O))))
        for _ in range(ndec): dom.add(tuple(randvec(s,E)))
    dom=sorted(dom); rnd.shuffle(dom)
    lines.append("DIR %d %d %d"%(d,len(dom),1 if d in inf else 0)); lines+=[" ".join(map(str,w)) for w in dom]
open(pre+".dom","w").write("\n".join(lines)+"\n")
open(pre+".info","w").write("N %d t %d E %d S0 %d\nINF %s\nAFF %s\n"%(N,t,E,S0," ".join(map(str,sorted(inf)))," ".join("%d,%d"%p for p in sorted(aff))))
print("seed",seed,"N",N,"t",t,"E",E,"S0",S0,"externals",17-E-t)
