// Second, independent implementation of the counting test (pair identity + Bonferroni) for one E.
// Enumerates multisets of per-direction profiles explicitly (no dynamic programming).
// Profile of a direction = (P, H): P = sum over its q affine lines of k(k-1), H = largest k,
// where k = e + t - 1 (direction in B, e = allowed pattern) or k = e + t (direction outside B).
// Survivor = multiset with sum P = |A|(|A|-1) and, for every r, (sum of the r largest H) - r(r-1)/2 <= |A|.
// usage: countcheck q t N E patfile
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int q,t,N,E,A,nB,nX,LO; static long T2;
static long BP[4096],BH[4096]; static int nb=0; static long XP[4096],XH[4096]; static int nx=0;
static long minB=1L<<60,maxB=-1,minX=1L<<60,maxX=-1;
static long cntP=0,surv=0; static long hs[64];
static void addprof(long*P,long*H,int*n,long p,long h){ for(int i=0;i<*n;i++) if(P[i]==p&&H[i]==h) return; P[*n]=p; H[*n]=h; (*n)++; }
static int cmpd(const void*a,const void*b){ long x=*(long*)a,y=*(long*)b; return (x<y)-(x>y); }
static void leaf(int nd){
  cntP++; long tmp[64]; memcpy(tmp,hs,sizeof(long)*nd); qsort(tmp,nd,sizeof(long),cmpd);
  long s=0; for(int r=1;r<=nd;r++){ s+=tmp[r-1]; if(s-(long)r*(r-1)/2>A) return; }
  surv++; if(surv<=3){ fprintf(stderr,"survivor H:"); for(int i=0;i<nd;i++) fprintf(stderr," %ld",tmp[i]); fprintf(stderr,"\n"); }
}
static void recX(int k,int from,long sp){
  if(k==nX){ if(sp==T2) leaf(nB+nX); return; }
  int left=nX-k-1;
  for(int i=from;i<nx;i++){ long s2=sp+XP[i]; if(s2+left*minX>T2 || s2+left*maxX<T2) continue; hs[nB+k]=XH[i]; recX(k+1,i,s2); }
}
static void recB(int k,int from,long sp){
  if(k==nB){ recX(0,0,sp); return; }
  int left=nB-k-1;
  for(int i=from;i<nb;i++){ long s2=sp+BP[i]; long lo=s2+left*minB+nX*(nX?minX:0), hi=s2+left*maxB+nX*(nX?maxX:0);
    if(lo>T2||hi<T2) continue; hs[k]=BH[i]; recB(k+1,i,s2); }
}
static int v[64];
static void comps(int k,int rem){
  if(k==q){ if(rem) return; long p=0,h=0; for(int c=0;c<q;c++){ long kk=v[c]+t; p+=kk*(kk-1); if(kk>h)h=kk; } addprof(XP,XH,&nx,p,h); return; }
  for(int x=0;x<=rem&&x<=E;x++){ v[k]=x; comps(k+1,rem-x); }
}
int main(int argc,char**argv){
  q=atoi(argv[1]);t=atoi(argv[2]);N=atoi(argv[3]);E=atoi(argv[4]); FILE*f=fopen(argv[5],"r");
  LO=N-(q+1)*t; A=N-t-E; nB=t+E; nX=q+1-t-E; T2=(long)A*(A-1);
  int e[64]; long npat=0;
  for(;;){ int ok=1; for(int i=0;i<=q;i++) if(fscanf(f,"%d",&e[i])!=1){ok=0;break;} if(!ok) break; npat++;
    int s=0,mx=0; for(int i=0;i<=q;i++){ s+=e[i]; if(i<q&&e[i]>mx) mx=e[i]; }
    if(e[q]!=E||mx>E||s!=N+q-(q+1)*t){ fprintf(stderr,"bad pattern\n"); return 1; }
    long p=0,h=0; for(int c=0;c<q;c++){ long kk=e[c]+t-1; p+=kk*(kk-1); if(kk>h)h=kk; } addprof(BP,BH,&nb,p,h); }
  if(nX>0) comps(0,LO-E);
  for(int i=0;i<nb;i++){ if(BP[i]<minB)minB=BP[i]; if(BP[i]>maxB)maxB=BP[i]; }
  for(int i=0;i<nx;i++){ if(XP[i]<minX)minX=XP[i]; if(XP[i]>maxX)maxX=XP[i]; }
  recB(0,0,0);
  printf("q=%d t=%d N=%d E=%d |A|=%d patterns %ld profiles B %d X %d: multisets with pair sum %ld: %ld, surviving Bonferroni: %ld\n",q,t,N,E,A,npat,nb,nx,T2,cntP,surv);
  return 0; }
