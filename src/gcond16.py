# Lemma conditions on G = sum g_i X^i Y^{D-i} for a t-fold blocking set of size N in PG(2,16):
# coefficients of S^{t-1} G at X^a Y^b (a+b = N-1, floor(a/16)+floor(b/16) < t) vanish, S = X^16 Y + X Y^16.
# S^{t-1} has 0/1 coefficients, so the conditions are F2-linear; prints a reduced basis.
import sys
q=16; t,N=map(int,sys.argv[1:3]); D=N+q-(q+1)*t
S=[1]  # coefficient list in X-degree of S^{t-1} (degree (q+1)(t-1))
for _ in range(t-1):
    n=[0]*(len(S)+q)
    for i,c in enumerate(S):
        if c: n[i+q]^=1; n[i+1]^=1
    S=n
rows=[]
for a in range(N):
    b=N-1-a
    if a//q+b//q<t:
        r=0
        for j,c in enumerate(S):
            i=a-j
            if c and 0<=i<=D: r|=1<<i
        if r: rows.append(r)
# gaussian elimination over F2
basis=[]
for r in rows:
    for b in basis:
        if r & (1<<(b.bit_length()-1)): r^=b
    if r:
        basis=[b^r if b & (1<<(r.bit_length()-1)) else b for b in basis]; basis.append(r)
basis.sort()
print(f"t={t} N={N} D={D} S^(t-1) X-degrees {[j for j,c in enumerate(S) if c]}")
for b in basis: print("  0 = "+" + ".join(f"g{i}" for i in range(D+1) if b>>i&1))
