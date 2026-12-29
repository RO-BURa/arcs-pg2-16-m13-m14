# Per-direction candidate file for one case (generalised: any t, N).
# usage: mkdom2.py patfile t N E ext1 ext2 ... > dom.txt
# Directions 0..15 = slopes, 16 = vertical. Output: "DIR d k inB" then k lines of 16 ints.
import sys, itertools
pat=sys.argv[1]; t,N,E=map(int,sys.argv[2:5]); ext=set(map(int,sys.argv[5:]))
P=[l.split()[:16] for l in open(pat)]
for l in open(pat): assert int(l.split()[16])==E
r=N-17*t-E   # excess sum over the 16 affine lines of a direction outside B
assert r>=0 and len(ext)==17-t-E
def vecs(n,parts,mx):
    if parts==0:
        if n==0: yield ()
        return
    for v in range(min(n,mx)+1):
        for rest in vecs(n-v,parts-1,mx): yield (v,)+rest
OV=[[str(x) for x in v] for v in vecs(r,16,E)]
out=[]
for d in range(17):
    V=OV if d in ext else P
    out.append("DIR %d %d %d"%(d,len(V),0 if d in ext else 1))
    out+=[" ".join(v) for v in V]
print("\n".join(out))
