# Annihilator over Z/16 of the module spanned by the line indicators of a set U of parallel classes in AG(2,16).
# usage: annih16.py d1 d2 ... (directions in U; 0..15 slopes, 16 vertical)  -> prints rank info; module function annihilator(U)
import sys
import numpy as np
from gf16 import MUL
M=16
def lineind(d,c):
    v=np.zeros(256,dtype=np.int64)
    for x in range(16):
        for y in range(16):
            cc = x if d==16 else (y^MUL[d][x])
            if cc==c: v[16*x+y]=1
    return v
def val2(a):
    a%=M
    if a==0: return 4
    k=0
    while a%2==0: a//=2; k+=1
    return k
def inv_odd(a):
    return pow(int(a)%M,-1,M)
def annihilator(U):
    """Return list of w (np arrays mod 16) generating {w : A w = 0 mod 16}, A rows = line indicators of U."""
    rows=[lineind(d,c) for d in U for c in range(16)]
    if not rows: return [np.eye(256,dtype=np.int64)[i] for i in range(256)]
    A=np.array(rows,dtype=np.int64)%M
    r,n=A.shape
    V=np.eye(n,dtype=np.int64)   # column operations: A_cur = A0 @ V (mod 16)  (we only need V)
    diag=[]
    row=0; col=0
    A=A.copy()
    piv_cols=[]
    t=0
    while t<min(r,n):
        sub=A[t:,t:]
        if not sub.any(): break
        # pivot of minimal valuation
        best=None;bv=5
        nz=np.argwhere(sub%M!=0)
        vals=[val2(sub[i,j]) for i,j in nz]
        k=int(np.argmin(vals)); i,j=nz[k]; i+=t; j+=t; bv=vals[k]
        A[[t,i]]=A[[i,t]]
        A[:,[t,j]]=A[:,[j,t]]; V[:,[t,j]]=V[:,[j,t]]
        p=int(A[t,t]); u=inv_odd(p>>bv)  # p = 2^bv * odd
        # scale column t by u (unit) so pivot = 2^bv
        A[:,t]=(A[:,t]*u)%M; V[:,t]=(V[:,t]*u)%M
        pv=1<<bv
        # eliminate column t below/above (rows): row_i -= (A[i,t]/pv) row_t
        f=(A[:,t]//pv)%M; f[t]=0
        A=(A - np.outer(f,A[t]))%M
        # eliminate row t to the right (columns): col_j -= (A[t,j]/pv) col_t
        g=(A[t]//pv)%M; g[t]=0
        A=(A - np.outer(A[:,t],g))%M
        V=(V - np.outer(V[:,t],g))%M
        diag.append(bv); t+=1
    gens=[]
    for i in range(n):
        if i<len(diag):
            k=diag[i]
            if k==0: continue
            gens.append((V[:,i]*(1<<(4-k)))%M)
        else:
            gens.append(V[:,i]%M)
    return gens, diag
if __name__=="__main__":
    U=list(map(int,sys.argv[1:]))
    gens,diag=annihilator(U)
    import collections
    print("U size",len(U),"diag valuations",dict(collections.Counter(diag)),"annihilator gens",len(gens))
    # verify
    A=np.array([lineind(d,c) for d in U for c in range(16)])
    W=np.array(gens)
    print("check A W^T == 0 mod 16:", not ((A@W.T)%16).any())
