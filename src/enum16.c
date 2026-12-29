// Enumerate local excess patterns for a t-fold blocking set B of size N in PG(2,16), lemma condition.
// Pattern: e[a] for a in F16 (line with factor (x - a)), e[16] at infinity (factor Y).
// G = Y^{e16} * prod (X - aY)^{e_a}, degree D = N + q - (q+1)t.
// Condition: coefficients of S^{t-1} G at X^i Y^{N-1-i} with floor(i/16)+floor((N-1-i)/16) < t vanish, S = X^16 Y + X Y^16.
// Here we fix e16 = E (given) and require all other entries <= E (L_infinity is a longest secant).
// Usage: enum16 t N E out.txt
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define Q 16
static unsigned char mul[16][16];
static int T,N,D,E; static long cnt=0,tot=0; static int e[17];
static unsigned char Sc[600]; static int Sdeg; static int nb; static int bad[600];
static unsigned char P[17][64]; // coefficient of x^i (X^i Y^{deg-i} of affine part h)
static FILE*out;
static int okleaf(unsigned char*h){
  // G coefficient at X^i Y^{D-i} = h[i] for i<=D (h has degree D-E, G = Y^E h(X,Y)) -> g_i = h_i
  for(int k=0;k<nb;k++){ int a=bad[k]; unsigned char s=0; for(int j=0;j<=Sdeg;j++) if(Sc[j]){int i=a-j; if(i>=0&&i<=D) s^=mul[h[i]][Sc[j]];} if(s) return 0;} return 1; }
static void rec(int k,int rem){
  if(k==Q){ if(rem) return; tot++; if(okleaf(P[Q])){cnt++; for(int i=0;i<=Q;i++) fprintf(out,"%d%c",e[i],i==Q?'\n':' ');} return; }
  int lim = rem<E?rem:E;
  unsigned char tmp[64]; memcpy(tmp,P[k],64);
  for(int v=0;v<=lim;v++){
    if(v>0){ // multiply tmp by (x - k) = (x + k)
      unsigned char nt[64]={0}; for(int d=0;d<63;d++){ nt[d+1]^=tmp[d]; nt[d]^=mul[tmp[d]][k]; } memcpy(tmp,nt,64); }
    // remaining entries must be able to absorb rem-v: (Q-1-k)*E >= rem-v
    if((long)(Q-1-k)*E < rem-v) continue;
    e[k]=v; memcpy(P[k+1],tmp,64); rec(k+1,rem-v);
  }
}
int main(int argc,char**argv){
  T=atoi(argv[1]); N=atoi(argv[2]); E=atoi(argv[3]); out=fopen(argv[4],"w");
  // GF(16), x^4+x+1
  for(int a=0;a<16;a++) for(int b=0;b<16;b++){ int r=0,x=a,y=b; while(y){ if(y&1) r^=x; y>>=1; x<<=1; if(x&16) x^=0x13; } mul[a][b]=r; }
  D=N+Q-(Q+1)*T;
  Sdeg=(Q+1)*(T-1); memset(Sc,0,sizeof Sc); Sc[0]=1; int cur=0;
  for(int r=0;r<T-1;r++){ unsigned char n2[600]={0}; for(int i=0;i<=cur;i++) if(Sc[i]){ n2[i+Q]^=Sc[i]; n2[i+1]^=Sc[i]; } cur+=Q; memcpy(Sc,n2,sizeof Sc); }
  int tdeg=N-1; nb=0; for(int a=0;a<=tdeg;a++){int b=tdeg-a; if(a/Q+b/Q<T) bad[nb++]=a;}
  fprintf(stderr,"q=16 t=%d N=%d degG=%d E=%d bad X-degrees:",T,N,D,E); for(int k=0;k<nb;k++) fprintf(stderr," %d",bad[k]); fprintf(stderr,"\n");
  fprintf(stderr,"S^{t-1} nonzero X-degrees:"); for(int j=0;j<=Sdeg;j++) if(Sc[j]) fprintf(stderr," %d",j); fprintf(stderr,"\n");
  memset(P,0,sizeof P); P[0][0]=1; e[16]=E; rec(0,D-E); fclose(out); printf("E=%d total %ld allowed %ld\n",E,tot,cnt); }
