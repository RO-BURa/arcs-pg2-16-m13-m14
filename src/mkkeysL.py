# Keys for program L. For a static direction order and per-direction difference modules Lambda_D (Z/16-span of the
# differences of the candidate vectors of D, as functions of the intercept), write for each depth j = 1..16 the
# annihilator W_j of M_j = sum over D in U_j = order[j..16] of the ridge functions of Lambda_D, as line sums
# wl[g][d][c] (all directions d).
# usage: mkkeysL.py out.keys listfile_for_B ext1,ext2,... order(17 numbers)
#   directions in B get Lambda = differences of the list in listfile_for_B (first 16 numbers per line);
#   directions outside B have a single candidate, Lambda = 0.
import sys, numpy as np
from annih16 import lineind
from gf16 import MUL
# alternative: mkkeysL.py out.keys --dom domfile order(17 numbers): Lambda_D from each direction's own list.
out=sys.argv[1]
DIFF={}
if sys.argv[2]=='--dom':
    lines=[l for l in open(sys.argv[3]).read().split("\n") if l.strip()]; i=0
    for d in range(17):
        tag,dd,k,ib=lines[i].split(); assert int(dd)==d; k=int(k); i+=1
        vs=[list(map(int,lines[i+j].split())) for j in range(k)]; i+=k
        DIFF[d]=np.array([[a-b for a,b in zip(v,vs[0])] for v in vs[1:]] or [[0]*16],dtype=np.int64)%16
    ext=set(d for d in range(17) if DIFF[d].shape[0]==1 and not DIFF[d].any())
    order=list(map(int,sys.argv[4:]))
else:
    lst=[list(map(int,l.split()[:16])) for l in open(sys.argv[2])]
    ext=set(int(x) for x in sys.argv[3].split(',') if x!='')
    order=list(map(int,sys.argv[4:]))
    diffs=np.array([[a-b for a,b in zip(v,lst[0])] for v in lst[1:]],dtype=np.int64)%16
    for d in range(17): DIFF[d]=diffs
assert sorted(order)==list(range(17))
L=np.array([[lineind(d,c) for c in range(16)] for d in range(17)])  # 17x16x256
def val2(a):
    a%=16
    if a==0: return 4
    k=0
    while a%2==0: a//=2; k+=1
    return k
def kernel_mod16(A):
    """generators of {w : A w = 0 mod 16}"""
    A=A.copy()%16; r,n=A.shape; V=np.eye(n,dtype=np.int64); diag=[]; t=0
    while t<min(r,n):
        sub=A[t:,t:]
        if not sub.any(): break
        nz=np.argwhere(sub!=0); vals=np.array([val2(sub[i,j]) for i,j in nz]); k=int(np.argmin(vals)); i,j=nz[k]; i+=t;j+=t; bv=int(vals[k])
        A[[t,i]]=A[[i,t]]; A[:,[t,j]]=A[:,[j,t]]; V[:,[t,j]]=V[:,[j,t]]
        p=int(A[t,t]); u=pow((p>>bv)%16,-1,16); A[:,t]=(A[:,t]*u)%16; V[:,t]=(V[:,t]*u)%16; pv=1<<bv
        f=(A[:,t]//pv)%16; f[t]=0; A=(A-np.outer(f,A[t]))%16
        g=(A[t]//pv)%16; g[t]=0; A=(A-np.outer(A[:,t],g))%16; V=(V-np.outer(V[:,t],g))%16
        diag.append(bv); t+=1
    gens=[]
    for i in range(n):
        if i<len(diag):
            if diag[i]==0: continue
            gens.append((V[:,i]*(1<<(4-diag[i])))%16)
        else: gens.append(V[:,i]%16)
    return np.array(gens,dtype=np.int64)
with open(out,"w") as f:
    f.write("ORDER "+" ".join(map(str,order))+"\n")
    for j in range(1,17):
        U=[d for d in order[j:] if d not in ext]
        rows=[]
        for d in U:
            # ridge function of a vector f over intercepts: sum_c f[c] * line(d,c)
            rows.append((DIFF[d]@L[d])%16)
        A=np.vstack(rows) if rows else np.zeros((1,256),dtype=np.int64)
        W=kernel_mod16(A)
        assert not ((A@W.T)%16).any()
        wl=np.einsum('dcq,gq->gdc',L,W)%16
        f.write("DEPTH %d %d\n"%(j,len(W)))
        for g in range(len(W)): f.write(" ".join(map(str,wl[g].reshape(-1)))+"\n")
        print("depth",j,"|U in B|",len(U),"gens",len(W),file=sys.stderr)
