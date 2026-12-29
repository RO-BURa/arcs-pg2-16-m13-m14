// Program L: static-order search with a Z/16 coset-lattice condition (generalises program K).
// For each direction D let v0_D be its first candidate and Lambda_D the Z/16-span of the differences of its
// candidates (as functions of the intercept). Every final choice has v_D in v0_D + Lambda_D, so after fixing
// order[0..k-1] the residual 7 - p - sum_{D in U_k} v0_D must lie in M_k = sum_{D in U_k} Lambda_D (ridge functions),
// U_k = order[k..16]. Tested with annihilator keys: W_k . p = W_k . (7 - sum_{U_k} v0_D) (mod 16).
// (Original program K comment follows; there Lambda_D = all functions and the offset vanishes.)
// After the directions order[0..k-1] are fixed, the sum p of their excess functions satisfies
// p = 7 + 16*[Q in B] - (sum over the remaining directions), so p mod 16 lies in the Z/16-span of the line indicators
// of the remaining directions U_k (the constant function is in that span). Tested with annihilator keys:
// for every generator w of the annihilator of U_k, w.p = 0 mod 16. Candidates for order[k] are found by binary search
// on their keys under W_{k+1}. Also: point feasibility (each point can still end at S0 or S1 with the remaining
// capacity) and the line rule (a fixed line of direction D must be able to hold exactly e+t-1 (D in B) or e+t
// (D not in B) affine points of B).
// usage: searchK dom.txt keys.txt t N E
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define ND 17
static int gm(int a,int b){ int r=0; for(int i=0;i<4;i++) if(b>>i&1) r^=a<<i; for(int i=7;i>=4;i--) if(r>>i&1) r^=0x13<<(i-4); return r; }
static int T,N,E,S0,S1; static int K[ND], IB[ND]; static unsigned char *V[ND];
static int ord[ND]; static int ptline[ND][256], linepts[ND][16][16];
static int G[ND+1]; static unsigned char *WL[ND+1]; // WL[j][(g*17+d)*16+c]
static unsigned char *KEY[ND+1][ND]; // KEY[j][i] : keys of candidates of direction ord[i] under W_j, K[ord[i]] x G[j]
static int *SORTED[ND]; // for depth k: candidate indices of ord[k] sorted by KEY[k+1][k]
static int cap[ND+1][256]; static int P[256]; static int ch[ND];
static unsigned char SUM[ND+1][ND+1][256]; // SUM[depth][j][g]: sum of keys of fixed directions under W_j (only j>depth used)
static long nodes[ND+2], sols; static int prog=0; static unsigned char TAU[ND+1][512]; static unsigned char *V0[ND];
static int needc(int d,int e){ return e + (IB[d]? T-1 : T); }
static int cmpk; static int cmpdepth;
static int cmpf(const void*a,const void*b){ int x=*(const int*)a,y=*(const int*)b; int j=cmpdepth+1; return memcmp(KEY[j][cmpdepth]+(size_t)x*G[j],KEY[j][cmpdepth]+(size_t)y*G[j],G[j]); }
static int check(int depth){
  for(int q=0;q<256;q++){ int p=P[q], r=cap[depth][q]; if(!((p<=S0&&p+r>=S0)||(p<=S1&&p+r>=S1))) return 0; }
  for(int i=0;i<depth;i++){ int d=ord[i]; for(int c=0;c<16;c++){ int nd=needc(d,V[d][16*ch[i]+c]); int lo=0,hi=0;
      for(int j=0;j<16;j++){ int q=linepts[d][c][j]; int p=P[q], r=cap[depth][q]; if(p>S0) lo++; if(p<=S1 && p+r>=S1) hi++; }
      if(lo>nd||hi<nd) return 0; } }
  return 1; }
static void go(int depth){
  if(depth==ND){ for(int q=0;q<256;q++) if(P[q]!=S0&&P[q]!=S1) return; sols++;
    printf("SOLUTION"); for(int i=0;i<ND;i++){ printf(" |%d:",ord[i]); for(int c=0;c<16;c++) printf("%d",V[ord[i]][16*ch[i]+c]); } printf("\n"); fflush(stdout); return; }
  int d=ord[depth]; int j=depth+1;
  int lo=0, hi=K[d];
  unsigned char target[512];
  if(j<=ND-1){ // need SUM[depth][j] + key == 0  -> key == -SUM
    for(int g=0;g<G[j];g++) target[g]=(TAU[j][g]+16-SUM[depth][j][g])&15;
    // binary search range of equal keys
    int a=0,b=K[d]; while(a<b){ int m=(a+b)/2; if(memcmp(KEY[j][depth]+(size_t)SORTED[depth][m]*G[j],target,G[j])<0) a=m+1; else b=m; } lo=a;
    b=K[d]; while(a<b){ int m=(a+b)/2; if(memcmp(KEY[j][depth]+(size_t)SORTED[depth][m]*G[j],target,G[j])<=0) a=m+1; else b=m; } hi=a;
  }
  for(int t=lo;t<hi;t++){ int k = (j<=ND-1)? SORTED[depth][t] : t; unsigned char*v=V[d]+16*k;
    for(int q=0;q<256;q++) P[q]+=v[ptline[d][q]];
    ch[depth]=k; nodes[depth+1]++;
    if(check(depth+1)){
      for(int jj=depth+2;jj<=ND-1;jj++){ unsigned char*kk=KEY[jj][depth]+(size_t)k*G[jj]; for(int g=0;g<G[jj];g++) SUM[depth+1][jj][g]=(SUM[depth][jj][g]+kk[g])&15; }
      go(depth+1);
    }
    for(int q=0;q<256;q++) P[q]-=v[ptline[d][q]];
    if(prog && depth<=1){ fprintf(stderr,"progress depth %d: %d/%d, nodes",depth,t-lo+1,hi-lo); for(int z=0;z<=ND;z++) fprintf(stderr," %ld",nodes[z]); fprintf(stderr,"\n"); }
  }
}
static void reduce(int d,int lammax,int bmax){ // keep lexicographically smallest in orbit (as program A)
  unsigned char *nv=malloc(16*(size_t)K[d]); int w=0;
  for(int k=0;k<K[d];k++){ unsigned char*v=V[d]+16*k; int keep=1;
    for(int l=1;l<=lammax;l++) for(int b=0;b<bmax;b++){ unsigned char im[16]; for(int c=0;c<16;c++) im[gm(l,c)^b]=v[c];
      int f=0; for(int j=0;j<K[d];j++) if(!memcmp(V[d]+16*j,im,16)){f=1;break;} if(!f){fprintf(stderr,"direction %d not closed\n",d); exit(2);}
      if(memcmp(im,v,16)<0) keep=0; }
    if(keep) memcpy(nv+16*(w++),v,16); }
  fprintf(stderr,"normalise dir %d: %d -> %d\n",d,K[d],w); V[d]=nv; K[d]=w; }
int main(int argc,char**argv){
  if(argc<6){fprintf(stderr,"usage: searchK dom keys t N E\n");return 1;}
  T=atoi(argv[3]); N=atoi(argv[4]); E=atoi(argv[5]); S0=N-17*T; S1=S0+16; prog=getenv("PROGRESS")!=NULL;
  for(int d=0;d<ND;d++){ int fill[16]={0}; for(int x=0;x<16;x++) for(int y=0;y<16;y++){ int c=(d==16)?x:(y^gm(d,x)); ptline[d][16*x+y]=c; linepts[d][c][fill[c]++]=16*x+y; } }
  FILE*f=fopen(argv[1],"r"); char tag[8];
  for(int d=0;d<ND;d++){ int dd; if(fscanf(f,"%7s %d %d %d",tag,&dd,&K[d],&IB[d])!=4||strcmp(tag,"DIR")||dd!=d){fprintf(stderr,"format\n");return 1;}
    V[d]=malloc(16*(size_t)K[d]); for(int k=0;k<16*K[d];k++){int x; if(fscanf(f,"%d",&x)!=1) return 1; if(x<0||x>E){fprintf(stderr,"range\n");return 1;} V[d][k]=x;}
    for(int k=0;k<K[d];k++){ int s=0; for(int c=0;c<16;c++) s+=V[d][16*k+c]; if(s!=(IB[d]?S1-E:S0-E)){fprintf(stderr,"sum\n");return 1;} } }
  fclose(f);
  f=fopen(argv[2],"r"); if(fscanf(f,"%7s",tag)!=1||strcmp(tag,"ORDER")) return 1; for(int i=0;i<ND;i++) if(fscanf(f,"%d",&ord[i])!=1) return 1;
  for(int j=1;j<=ND-1;j++){ int jj; if(fscanf(f,"%7s %d %d",tag,&jj,&G[j])!=3||jj!=j){fprintf(stderr,"keys format\n");return 1;} WL[j]=malloc((size_t)G[j]*ND*16);
    for(size_t z=0;z<(size_t)G[j]*ND*16;z++){int x; if(fscanf(f,"%d",&x)!=1) return 1; WL[j][z]=x;} }
  fclose(f);
  if(!IB[ord[0]]||!IB[ord[1]]){fprintf(stderr,"order must start with two directions in B\n");return 1;}
  for(int d=0;d<ND;d++){ V0[d]=malloc(16); memcpy(V0[d],V[d],16); }
  { const char*nm=getenv("NORM"); if(!nm) nm="full"; fprintf(stderr,"NORM=%s\n",nm);
    if(!strcmp(nm,"full")){ reduce(ord[0],15,16); reduce(ord[1],1,16); } else if(!strcmp(nm,"hom")) reduce(ord[0],15,1); }
  // keys
  for(int j=1;j<=ND-1;j++) for(int i=0;i<j;i++){ int d=ord[i]; KEY[j][i]=malloc((size_t)K[d]*G[j]+1);
      for(int k=0;k<K[d];k++) for(int g=0;g<G[j];g++){ int s=0; for(int c=0;c<16;c++) s+=V[d][16*k+c]*WL[j][((size_t)g*ND+d)*16+c]; KEY[j][i][(size_t)k*G[j]+g]=s&15; } }
  // targets: TAU[j] = W_j . (7 * 1 - sum_{D in U_j} ridge(v0_D)); W_j . 1 = sum over c of the line sums of any one direction
  for(int j=1;j<=ND-1;j++) for(int g=0;g<G[j];g++){ int s1=0; for(int c=0;c<16;c++) s1+=WL[j][((size_t)g*ND+0)*16+c];
      int t=S0*s1; for(int i=j;i<ND;i++){ int d=ord[i]; for(int c=0;c<16;c++) t-=V0[d][c]*WL[j][((size_t)g*ND+d)*16+c]; } TAU[j][g]=((t%16)+16)%16; }
  // sanity: every candidate of a remaining direction differs from v0 by an element annihilated by W_j
  for(int j=1;j<=ND-1;j++) for(int i=j;i<ND;i++){ int d=ord[i]; for(int k=0;k<K[d];k++) for(int g=0;g<G[j];g++){ int t=0; for(int c=0;c<16;c++) t+=(V[d][16*k+c]-V0[d][c])*WL[j][((size_t)g*ND+d)*16+c]; if(((t%16)+16)%16){fprintf(stderr,"bad annihilator (dir %d)\n",d);return 1;} } }
  for(int k=0;k<ND-1;k++){ int d=ord[k]; SORTED[k]=malloc(sizeof(int)*K[d]); for(int i=0;i<K[d];i++) SORTED[k][i]=i; cmpdepth=k; qsort(SORTED[k],K[d],sizeof(int),cmpf); }
  for(int q=0;q<256;q++) cap[ND][q]=0;
  for(int i=ND-1;i>=0;i--){ int d=ord[i]; int mx[16]={0}; for(int k=0;k<K[d];k++) for(int c=0;c<16;c++) if(V[d][16*k+c]>mx[c]) mx[c]=V[d][16*k+c];
    for(int q=0;q<256;q++) cap[i][q]=cap[i+1][q]+mx[ptline[d][q]]; }
  fprintf(stderr,"order:"); for(int i=0;i<ND;i++) fprintf(stderr," %d(%d)",ord[i],K[ord[i]]); fprintf(stderr,"\nannihilator sizes:"); for(int j=1;j<ND;j++) fprintf(stderr," %d",G[j]); fprintf(stderr,"\n");
  memset(P,0,sizeof P); memset(SUM,0,sizeof SUM); nodes[0]=1; if(check(0)) go(0);
  printf("nodes per depth:"); for(int i=0;i<=ND;i++) printf(" %ld",nodes[i]); printf("\nsolutions %ld\n",sols); return 0; }
