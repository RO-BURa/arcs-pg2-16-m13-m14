// Independent pattern enumerator (check of enum16): expands the full top form
//   F = Y^{t-1+E} * prod_{a in F16} (X + aY)^{t-1+e_a}   (degree N-1, char 2 so X - aY = X + aY)
// and tests membership in I^t, I = (X^16, Y^16): all coefficients at X^i Y^{N-1-i} with
// floor(i/16) + floor((N-1-i)/16) < t must vanish. No use of S = X^16 Y + X Y^16.
// Field arithmetic by log/antilog tables (generator x of x^4+x+1). DFS over a = 15 down to 0.
// usage: enumB t N E out.txt   (e_inf = E, affine entries <= E, affine sum = N+16-17t-E)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int LG[16], EX[30];
static inline int fm(int a,int b){ return (a&&b)? EX[LG[a]+LG[b]] : 0; }
static int T,N,E,DEG; static int e[17]; static long tot,cnt; static FILE*out;
static int poly[17][200]; static int pdeg[17];
static int isbad[200];
static void mulpow(int*src,int sd,int a,int k,int*dst,int*dd){ // dst = src * (x + a)^k, x <-> X, constant <-> Y
  int tmp[200],nd=sd; memcpy(tmp,src,sizeof(int)*(sd+1));
  for(int r=0;r<k;r++){ int nt[200]; nt[0]=fm(tmp[0],a); for(int i=1;i<=nd;i++) nt[i]=tmp[i-1]^fm(tmp[i],a); nt[nd+1]=tmp[nd]; nd++; memcpy(tmp,nt,sizeof(int)*(nd+1)); }
  memcpy(dst,tmp,sizeof(int)*(nd+1)); *dd=nd; }
static void rec(int idx,int a,int rem){ // idx = depth, a = field element being assigned (15..0)
  if(a<0){ if(rem) return; tot++;
    // poly[idx] is prod (X + aY)^{t-1+e_a} as polynomial in X (Y implicit); times Y^{t-1+E}: shifts Y-degree only.
    // coefficient of X^i Y^{N-1-i} in F = poly coefficient i (degree of poly = 16(t-1) + sum e_a, Y-power fills the rest)
    int d=pdeg[idx]; for(int i=0;i<=d;i++) if(poly[idx][i] && isbad[i]) return;
    cnt++; for(int i=0;i<16;i++) fprintf(out,"%d ",e[i]); fprintf(out,"%d\n",E); return; }
  int lim = rem<E?rem:E;
  for(int v=lim; v>=0; v--){ if(a*E < rem-v) break; e[a]=v; mulpow(poly[idx],pdeg[idx],a,T-1+v,poly[idx+1],&pdeg[idx+1]); rec(idx+1,a-1,rem-v); }
}
int main(int argc,char**argv){ T=atoi(argv[1]); N=atoi(argv[2]); E=atoi(argv[3]); out=fopen(argv[4],"w");
  int x=1; for(int i=0;i<15;i++){ EX[i]=x; LG[x]=i; x<<=1; if(x&16) x^=0x13; } for(int i=15;i<30;i++) EX[i]=EX[i-15];
  DEG=N-1; for(int i=0;i<=DEG;i++) isbad[i]= (i/16 + (DEG-i)/16) < T;
  int affsum=N+16-17*T-E; poly[0][0]=1; pdeg[0]=0; rec(0,15,affsum);
  fclose(out); printf("enumB t=%d N=%d E=%d total %ld allowed %ld\n",T,N,E,tot,cnt); }
