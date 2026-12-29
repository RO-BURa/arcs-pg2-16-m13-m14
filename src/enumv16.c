// Second enumerator (interpolation form) of the local excess patterns of a t-fold blocking set of size N in PG(2,16).
// G = Y^E h(X,Y), h(x) = prod_{c in F16} (x - c)^{e_c}, deg h = d = D - E, D = N + 16 - 17t, lo = D - 15.
// The lemma says g_lo = ... = g_15 = 0 (gcond16.py). Writing h = u (x^16 - x) + r with deg r <= 15, this is deg r <= lo - 1,
// and r interpolates v(c) = h(c), which vanishes exactly on the support Sigma. So a pattern is allowed iff
// Sigma = F16, or |Sigma| <= lo - 1 and sum_c v(c) c^k = 0 for k = 0..15-lo.
// Output: all patterns with e_inf = E and all e_c <= E, one per line "e_0 .. e_15 E" (field elements in the
// polynomial basis of F2[x]/(x^4+x+1), as enum16.c). usage: enumv16 t N E out.txt
#include <stdio.h>
#include <stdlib.h>
static int mul[16][16], pw[16][17];
static int T,N,E,D,LO,d; static int e[16]; static long cnt=0; static FILE*out;
static void emit(void){ for(int i=0;i<16;i++) fprintf(out,"%d ",e[i]); fprintf(out,"%d\n",E); cnt++; }
static int powr(int a,int k){ int r=1; for(int i=0;i<k;i++) r=mul[r][a]; return r; }
static int sig[16], ns;
static void test(void){ // e on sig set, compute moments
  int mom[16]={0}; int K=15-LO;
  for(int c=0;c<16;c++){ if(e[c]) continue; int v=1; for(int i=0;i<ns;i++){ int a=sig[i]; v=mul[v][pw[c^a][e[a]]]; }
    for(int k=0;k<=K;k++) mom[k]^=mul[v][pw[c][k]]; }
  for(int k=0;k<=K;k++) if(mom[k]) return; emit(); }
static void expo(int i,int rem){ // assign exponents 1..E to sig[i..]
  if(i==ns){ if(rem==0) test(); return; }
  int left=ns-i-1;
  for(int x=1;x<=E && x<=rem-left;x++){ if((long)left*E < rem-x) continue; e[sig[i]]=x; expo(i+1,rem-x); }
  e[sig[i]]=0; }
static void subsets(int from,int k,int maxk){
  if(k>0){ ns=k; expo(0,d); }
  if(k==maxk) return;
  for(int c=from;c<16;c++){ sig[k]=c; subsets(c+1,k+1,maxk); } }
static void full(int c,int rem){ // all e_c >= 1
  if(c==16){ if(rem==0) emit(); return; }
  for(int x=1;x<=E && x<=rem-(15-c);x++){ if((long)(15-c)*E < rem-x) continue; e[c]=x; full(c+1,rem-x); } e[c]=0; }
int main(int argc,char**argv){
  T=atoi(argv[1]); N=atoi(argv[2]); E=atoi(argv[3]); out=fopen(argv[4],"w");
  for(int a=0;a<16;a++) for(int b=0;b<16;b++){ int r=0,x=a,y=b; while(y){ if(y&1) r^=x; y>>=1; x<<=1; if(x&16) x^=0x13; } mul[a][b]=r; }
  for(int a=0;a<16;a++) for(int k=0;k<=16;k++) pw[a][k]=powr(a,k);
  D=N+16-17*T; LO=D-15; d=D-E;
  if(LO<1||LO>15){ fprintf(stderr,"lo=%d out of range\n",LO); return 1; }
  if(d<=0){ fprintf(stderr,"d<=0\n"); return 1; }
  int maxk = LO-1 < d ? LO-1 : d; if(maxk>16) maxk=16;
  subsets(0,0,maxk);
  if(d>=16) full(0,d);
  fclose(out); printf("t=%d N=%d E=%d D=%d lo=%d: allowed %ld\n",T,N,E,D,LO,cnt); return 0; }
