# For a positive control (control16.py .info): types (value counts 0..12) of the 17 excesses through every affine
# point of the planted set B. usage: ctltypes.py info > types.txt
import sys
import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from gf16 import MUL
I={}
for l in open(sys.argv[1]):
    k,*r=l.split(); I[k]=r
t=int(I['N'][2]); inf=set(map(int,I['INF'])); aff=set(tuple(map(int,p.split(','))) for p in I['AFF'])
def c(d,x,y): return x if d==16 else (y^MUL[d][x])
T=set()
for (x,y) in aff:
    ex=[]
    for d in range(17):
        k=sum(1 for (u,v) in aff if c(d,u,v)==c(d,x,y))+(d in inf)
        ex.append(k-t)
    cnt=[0]*13
    for e in ex: cnt[e]+=1
    T.add(tuple(cnt))
for tt in sorted(T): print(*tt)
