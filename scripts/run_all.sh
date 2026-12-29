#!/bin/sh
# Reproduction of every step, in the order used. Run from an empty work directory:
#   mkdir work && cp src/* lists/* scripts/* work/ && cd work && gunzip -f *.gz && sh run_all.sh
# Needs gcc, Python 3 with numpy (for mkkeysL.py). Total about 30 CPU hours; steps 6-8 are the long ones and can be
# run in parallel (one process per line of the job lists).
set -e
mkdir -p pat patv runs logs
gcc -O3 -march=native -o enum16 enum16.c
gcc -O3 -march=native -o enumv16 enumv16.c
gcc -O2 -o countcheck countcheck.c
gcc -O3 -march=native -o searchL searchL.c
gcc -O3 -march=native -o searchM searchM.c
gcc -O2 -o dualhyp dualhyp.c

# 1. lemma conditions
for a in "4 74" "4 75" "4 76" "4 77" "3 59" "3 60"; do python3 gcond16.py $a; done > logs/gcond16.txt

# 2. pattern lists, two enumerators (lists for D = 25 are written as p3_60_E*; (4,77) has the same D)
for s in "4 74 6" "4 74 13" "4 75 6" "4 75 7" "4 75 13" "4 76 6" "4 76 7" "4 76 8" "4 76 13" \
         "3 59 5" "3 59 6" "3 59 7" "3 59 8" "3 59 14" "3 60 5" "3 60 6" "3 60 7" "3 60 8" "3 60 9" "4 77 13"; do
  set -- $s; ./enum16 $1 $2 $3 pat/p$1_$2_E$3.txt 2>/dev/null; ./enumv16 $1 $2 $3 patv/p$1_$2_E$3.txt
  [ "$(sort pat/p$1_$2_E$3.txt | sha256sum)" = "$(sort patv/p$1_$2_E$3.txt | sha256sum)" ] || { echo "lists differ: $s"; exit 1; }
done
for E in 1 2 3 4; do ./enumv16 3 60 $E patv/p3_60_E$E.txt; done      # for the point types only

# 3. counting test, two programs
for s in "4 74 6 p4_74" "4 75 6 p4_75" "4 75 7 p4_75" "4 76 6 p4_76" "4 76 7 p4_76" "4 76 8 p4_76" \
         "3 59 5 p3_59" "3 59 6 p3_59" "3 59 7 p3_59" "3 59 8 p3_59" \
         "4 77 5 p3_60" "4 77 6 p3_60" "4 77 7 p3_60" "4 77 8 p3_60" "4 77 9 p3_60"; do
  set -- $s; python3 count16.py 16 $1 $2 $3 patv/$4_E$3.txt; ./countcheck 16 $1 $2 $3 patv/$4_E$3.txt
done > logs/counting.txt 2>&1
python3 survivors.py 16 4 77 9 patv/p3_60_E9.txt surv_77_9.txt
python3 survivors.py 16 4 77 8 patv/p3_60_E8.txt surv_77_8.txt
python3 cases16.py 4 5 6 > cases456.txt

# 4. searches for (3,59,8) and (4,76,8): programs L and M
runcase(){ # tag t N E list ext...
  tag=$1; t=$2; N=$3; E=$4; pf=$5; shift 5
  python3 mkdom2.py $pf $t $N $E "$@" > runs/$tag.dom
  B=$(python3 -c "import sys; e=set(map(int,sys.argv[1:])); print(' '.join(str(d) for d in range(17) if d not in e))" "$@")
  python3 mkkeysL.py runs/$tag.keys --dom runs/$tag.dom $B "$@" 2>/dev/null
  ./searchL runs/$tag.dom runs/$tag.keys $t $N $E > runs/$tag.L.out 2>&1
  ./searchM runs/$tag.dom $t $N $E > runs/$tag.M.out 2>&1
}
i=0; grep "^6 " cases456.txt | while read k o a b c d e f; do runcase n59_E8_c$i 3 59 8 patv/p3_59_E8.txt $a $b $c $d $e $f; i=$((i+1)); done
i=0; grep "^5 " cases456.txt | while read k o a b c d e; do runcase n76_E8_c$i 4 76 8 patv/p4_76_E8.txt $a $b $c $d $e; i=$((i+1)); done

# 5. N = 77, E = 8: structure, dual hyperovals (mod 4), concurrent branch
./dualhyp > dualhyp.txt 2> logs/dualhyp.log; python3 mkreps.py dualhyp.txt > dualhyp_reps.txt
for e in "0,1,2,3,4" "0,1,2,3,8" "0,1,2,3,16" "0,1,2,10,13"; do python3 mod4hyp2.py patv/p3_59_E8.txt 9 $e dualhyp_reps.txt; done > logs/mod4hyp2.txt
i=0; for e in "0 1 2 3 4" "0 1 2 3 8" "0 1 2 3 16" "0 1 2 10 13"; do
  python3 mkdom_conc.py patv/p3_59_E8.txt patv/p3_60_E8.txt 8 $e > runs/n77_E8conc_c$i.dom
  python3 filt_a0.py runs/n77_E8conc_c$i.dom runs/n77_E8conc_c${i}_a0.dom surv_77_8.txt surv_77_8_a0.txt
  TYPES=types_D25.txt HOM=1 SURV=surv_77_8_a0.txt ./searchM runs/n77_E8conc_c${i}_a0.dom 4 77 8 > runs/n77_E8conc_c${i}_a0.M.out 2>&1
  B=$(python3 -c "import sys; e=set(map(int,sys.argv[1:])); print(' '.join(str(d) for d in range(17) if d not in e))" $e)
  python3 mkkeysL.py runs/n77_E8conc_c${i}_a0.keys --dom runs/n77_E8conc_c${i}_a0.dom $B $e 2>/dev/null
  NORM=hom ./searchL runs/n77_E8conc_c${i}_a0.dom runs/n77_E8conc_c${i}_a0.keys 4 77 8 > runs/n77_E8conc_c${i}_a0.L.out 2>&1
  i=$((i+1))
done

# 6. N = 77, E = 9: branches by the all-ones direction (surv_77_9_a1.txt = rows of surv_77_9.txt with first entry 1)
python3 -c "
L=open('surv_77_9.txt').read().split('\n'); n=int(L[0].split()[1]); P=L[1:1+n]; V=[l for l in L[2+n:] if l.strip() and l.split()[0]=='1']
open('surv_77_9_a1.txt','w').write('PROFILES %d\n'%n+'\n'.join(P)+'\nVECTORS %d\n'%len(V)+'\n'.join(V)+'\n')"
i=0; grep "^4 " cases456.txt | while read k o a b c d; do
  python3 mkdom2.py patv/p3_60_E9.txt 4 77 9 $a $b $c $d > runs/n77_E9_c$i.dom
  for d1 in $(python3 -c "import sys; e=set(map(int,sys.argv[1:])); print(' '.join(str(d) for d in range(17) if d not in e))" $a $b $c $d); do
    python3 mkdom_t1.py runs/n77_E9_c$i.dom $d1 > runs/n77_E9_c${i}_t$d1.dom
    SURV=surv_77_9_a1.txt ./searchM runs/n77_E9_c${i}_t$d1.dom 4 77 9 > runs/n77_E9_c${i}_t$d1.M.out 2>&1
  done
  i=$((i+1))
done
# L on the branch files of cases 0 and 1 (runLc.sh: keys from each file's own lists), and on the whole case 2
for f in runs/n77_E9_c0_t*.dom runs/n77_E9_c1_t*.dom; do sh runLc.sh $f 4 77 9 full; done
python3 mkkeysL.py runs/n77_E9_c2.keys --dom runs/n77_E9_c2.dom 3 4 5 6 7 8 9 11 12 13 14 15 16 0 1 2 10 2>/dev/null
./searchL runs/n77_E9_c2.dom runs/n77_E9_c2.keys 4 77 9 > runs/n77_E9_c2.L.out 2>&1

# 7. positive controls for program M
for s in 1 2; do for t in 3 4; do python3 control16.py $s $t 6 ctl_t${t}_s$s; done; done
for f in ctl_t3_s1 ctl_t3_s2 ctl_t4_s1 ctl_t4_s2; do read -r _ N _ t _ E _ < $f.info; ./searchM $f.dom $t $N $E > $f.M.out 2>/dev/null; python3 checkctl.py $f.info $f.M.out; done
grep -h "^solutions" runs/*.out | sort | uniq -c
