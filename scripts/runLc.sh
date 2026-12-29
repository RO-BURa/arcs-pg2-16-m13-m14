#!/bin/sh
# runLc.sh dom t N E norm   (keys from the dom's own lists; order: directions in B, then outside)
f=$1; t=$2; N=$3; E=$4; nm=$5; b=${f%.dom}
ORD=$(python3 -c "
L=open('$f').read().split('\n'); i=0; B=[]; B1=[]; X=[]
for d in range(17):
    tag,dd,k,ib=L[i].split(); i+=1+int(k); (X if not int(ib) else (B if int(k)>1 else B1)).append(d)
print(' '.join(map(str,B+B1+X)))")
[ -s $b.keys ] || python3 mkkeysL.py $b.keys --dom $f $ORD 2>/dev/null
s=$(date +%s); NORM=$nm ./searchL $f $b.keys $t $N $E > $b.L.out 2> $b.L.err; echo "$b L $(tail -1 $b.L.out) $(( $(date +%s)-s ))s"
