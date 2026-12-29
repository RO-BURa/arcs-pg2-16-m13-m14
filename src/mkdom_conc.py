# Domain file for the concurrent branch (all 17 extra lines through the origin, g_D = 0) of a case whose patterns are
# w + e_g, w in W (constant mod 2). Directions in B: w + e_0 for w in W with max <= E (each checked to be in the full
# list); directions outside B: the unit vector e_0.
# usage: mkdom_conc.py Wfile fullfile E ext1 ext2 ...
import sys
W=[tuple(map(int,l.split()[:16])) for l in open(sys.argv[1])]
F=set(tuple(map(int,l.split()[:16])) for l in open(sys.argv[2])); E=int(sys.argv[3]); ext=set(map(int,sys.argv[4:]))
out=[]
for d in range(17):
    if d in ext: V=[tuple(1 if c==0 else 0 for c in range(16))]
    else:
        V=[]
        for w in W:
            v=list(w); v[0]+=1
            if max(v)<=E: v=tuple(v); assert v in F; V.append(v)
    out.append("DIR %d %d %d"%(d,len(V),0 if d in ext else 1)); out+=[" ".join(map(str,v)) for v in V]
print("\n".join(out))
