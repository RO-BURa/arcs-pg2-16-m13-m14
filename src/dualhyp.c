// Enumerate sets of 17 affine lines of AG(2,16), one in each parallel class, no three concurrent
// (with the line at infinity: dual hyperovals of PG(2,16) containing it). Translation-normalised: the vertical line and
// the slope-0 line pass through the origin (gamma_16 = gamma_0 = 0). Line of slope s: y = s x + g; vertical: x = g.
// Output: one line per set: gamma_0 ... gamma_16.
#include <stdio.h>
static int mul[16][16]; static int g[17]; static int cnt[256]; static long sols;
static void pts(int d,int c,int*out){ int k=0; for(int x=0;x<16;x++) for(int y=0;y<16;y++){ int cc=(d==16)?x:(y^mul[d][x]); if(cc==c) out[k++]=16*x+y; } }
static int P[17][16][16];
static void rec(int d){ // directions order: 16, 0, 1..15
  if(d==16){ sols++; for(int i=0;i<17;i++) printf("%d%c",g[i],i==16?'\n':' '); return; }
  for(int c=0;c<16;c++){ if(d==0 && c) break; int ok=1; for(int j=0;j<16;j++) if(cnt[P[d][c][j]]>=2){ok=0;break;} if(!ok) continue;
    g[d]=c; for(int j=0;j<16;j++) cnt[P[d][c][j]]++; rec(d+1); for(int j=0;j<16;j++) cnt[P[d][c][j]]--; }
}
int main(){ for(int a=0;a<16;a++) for(int b=0;b<16;b++){ int r=0,x=a,y=b; while(y){ if(y&1) r^=x; y>>=1; x<<=1; if(x&16) x^=0x13; } mul[a][b]=r; }
  for(int d=0;d<17;d++) for(int c=0;c<16;c++) pts(d,c,P[d][c][0]?P[d][c]:P[d][c]);
  g[16]=0; for(int j=0;j<16;j++) cnt[P[16][0][j]]++;
  rec(0); fprintf(stderr,"sets %ld\n",sols); return 0; }
