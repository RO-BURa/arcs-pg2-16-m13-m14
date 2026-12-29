# Concurrent branch of N = 77, E = 8: no direction in B has w of the all-ones type (README step 5), i.e. remove the
# vector e_0 + (1,...,1) = (2,1,...,1) from every direction in B, and the survivor vectors with that profile (200,5).
# usage: filt_a0.py dom_in dom_out surv_in surv_out
import sys
L=open(sys.argv[1]).read().split('\n'); j=0; out=[]
for d in range(17):
    tag,dd,k,ib=L[j].split(); k=int(k); j+=1; V=L[j:j+k]; j+=k
    if int(ib): V=[v for v in V if list(map(int,v.split()))!=[2]+[1]*15]
    out.append(f"DIR {d} {len(V)} {ib}"); out+=V
open(sys.argv[2],'w').write("\n".join(out)+"\n")
L=open(sys.argv[3]).read().split('\n'); n=int(L[0].split()[1]); prof=L[1:1+n]; vec=[l for l in L[2+n:] if l.strip()]
i200=prof.index('200 5'); keep=[v for v in vec if int(v.split()[i200])==0]
open(sys.argv[4],'w').write("PROFILES %d\n"%n+"\n".join(prof)+"\nVECTORS %d\n"%len(keep)+"\n".join(keep)+"\n"); print(len(keep),"vectors with a=0")
