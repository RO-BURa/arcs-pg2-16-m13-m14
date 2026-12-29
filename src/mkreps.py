# Classes of the translation-normalised dual hyperoval sets (dualhyp.txt) under homotheties g -> l g; writes the
# lexicographically smallest member of each class.  usage: mkreps.py dualhyp.txt > dualhyp_reps.txt
import sys
from gf16 import MUL
H=[tuple(map(int,l.split())) for l in open(sys.argv[1])]
S=set(H); seen=set(); reps=[]
for h in H:
    if h in seen: continue
    orb=set(tuple(MUL[l][x] for x in h) for l in range(1,16)); assert orb<=S
    seen|=orb; reps.append(min(orb))
sys.stdout.write("".join(" ".join(map(str,r))+"\n" for r in reps))
print(len(H),"sets,",len(reps),"classes",file=sys.stderr)
