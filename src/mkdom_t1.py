# Branch of an E = 9 (or concurrent E = 8) case by the direction carrying the all-ones-type vector.
# In these cases the counting argument forces a direction with two lines of excess 8, so (README, step 5) exactly one
# direction in B has the vector of the all-ones type (w = 1 + ...): direction d1 keeps only those vectors, every other
# direction in B loses them.  A vector is "all-ones type" if all its entries are odd.
# usage: mkdom_t1.py dom d1 > dom_d1
import sys
L=open(sys.argv[1]).read().split("\n"); d1=int(sys.argv[2]); i=0; out=[]
for d in range(17):
    tag,dd,k,ib=L[i].split(); k=int(k); i+=1; V=L[i:i+k]; i+=k
    if int(ib):
        odd=[v for v in V if all(int(x)%2 for x in v.split())]
        V = odd if d==d1 else [v for v in V if v not in odd]
        assert d!=d1 or V
    elif d==d1: raise SystemExit("d1 not in B")
    out.append("DIR %d %d %s"%(d,len(V),ib)); out+=V
print("\n".join(out))
