# Profile-count vectors allowed by the counting test, for pruning inside a search.
# Profile of a direction = (P, H), P = sum k(k-1) over its 16 affine lines, H = largest k, k = e + t - 1 (in B) or e + t.
# Writes the distinct in-B profiles and every vector (n_1..n_m) of counts of in-B profiles that can be completed by
# the outside directions to sum P = |A|(|A|-1) and passes the Bonferroni test.
# usage: survivors.py q t N E patfile out.txt
import sys, itertools
q,t,N,E=map(int,sys.argv[1:5]); pf=sys.argv[5]; outf=sys.argv[6]
nB=t+E; nO=q+1-t-E; A=N-t-E; target=A*(A-1)
def prof(ks): return (sum(k*(k-1) for k in ks), max(ks))
inb=sorted(set(prof([e+t-1 for e in map(int,l.split()[:q])]) for l in open(pf)))
s=N-(q+1)*t-E
def comps(n,parts,mx):
    if parts==0:
        if n==0: yield ()
        return
    for v in range(min(n,mx),-1,-1):
        for r in comps(n-v,parts-1,v): yield (v,)+r
out=sorted(set(prof([e+t for e in c]) for c in comps(s,q,E))) if nO else []
def bonf(hs):
    hs=sorted(hs,reverse=True); return max(sum(hs[:m])-m*(m-1)//2 for m in range(1,len(hs)+1))
res=[]
def vecs(n,m):
    if m==1: yield (n,); return
    for a in range(n+1):
        for r in vecs(n-a,m-1): yield (a,)+r
for cnt in vecs(nB,len(inb)):
    spB=sum(c*p[0] for c,p in zip(cnt,inb)); hB=[p[1] for c,p in zip(cnt,inb) for _ in range(c)]
    ok=False
    for oc in itertools.combinations_with_replacement(range(len(out)),nO):
        if spB+sum(out[i][0] for i in oc)!=target: continue
        if bonf(hB+[out[i][1] for i in oc])>A: continue
        ok=True; break
    if nO==0: ok = spB==target and bonf(hB)<=A
    if ok: res.append(cnt)
with open(outf,"w") as f:
    f.write("PROFILES %d\n"%len(inb)); f.writelines("%d %d\n"%p for p in inb)
    f.write("VECTORS %d\n"%len(res)); f.writelines(" ".join(map(str,c))+"\n" for c in res)
print(f"q={q} t={t} N={N} E={E}: {len(inb)} in-B profiles, {len(out)} outside profiles, {len(res)} allowed count vectors")
