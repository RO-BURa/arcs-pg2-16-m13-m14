# Counting check (pair identity + Bonferroni) for a t-fold blocking set B, |B| = N, in PG(2,q),
# with a longest secant L_inf of excess E.  Usage: python3 count16.py q t N E patfile
import sys, itertools
from collections import defaultdict
q,t,N,E=map(int,sys.argv[1:5]); pf=sys.argv[5]
nB=t+E; nO=q+1-t-E; A=N-t-E; target=A*(A-1)
def prof(ks): return (sum(k*(k-1) for k in ks), max(ks))
inb=set()
for l in open(pf):
    p=list(map(int,l.split()))
    assert p[q]==E and max(p)==E and sum(p)==N+q-(q+1)*t
    inb.add(prof([e+t-1 for e in p[:q]]))
s=N-(q+1)*t-E   # excess sum over the q affine lines of an outside direction
out=set()
if nO>0:
    assert s>=0
    def comps(n,parts,mx):
        if parts==0:
            if n==0: yield ()
            return
        for v in range(min(n,mx),-1,-1):
            for r in comps(n-v,parts-1,v): yield (v,)+r
    for c in comps(s,q,E): out.add(prof([e+t for e in c]))
print(f"q={q} t={t} N={N} E={E}: |A|={A}, directions in B {nB}, outside {nO}, need sum P = {target}")
print(" in-B profiles (P,H):",sorted(inb)); print(" outside profiles (P,H):",sorted(out))
# DP: state = (sumP, sorted tuple of H values)  -- keep all H
def dp(profs,n,start):
    st={start}
    for _ in range(n):
        ns=set()
        for (sp,hs) in st:
            for (P,H) in profs:
                ns.add((sp+P,tuple(sorted(hs+(H,),reverse=True))))
        st=ns
    return st
st=dp(sorted(inb),nB,(0,())) if inb else set()
if nB>0 and not inb: print(" no in-B profile: impossible"); print("RESULT: excluded"); sys.exit()
st=dp(sorted(out),nO,None) if False else st
# add outside directions
for _ in range(nO):
    st={(sp+P,tuple(sorted(hs+(H,),reverse=True))) for (sp,hs) in st for (P,H) in out}
surv=[]
for (sp,hs) in st:
    if sp!=target: continue
    bon=max(sum(hs[:m])-m*(m-1)//2 for m in range(1,len(hs)+1))
    if bon>A: continue
    surv.append((sp,hs,bon))
print(f" combinations with sum P = target: {sum(1 for x in st if x[0]==target)}, surviving Bonferroni: {len(surv)}")
for x in surv[:20]: print("  ",x)
print("RESULT:", "excluded" if not surv else f"{len(surv)} survive")
