// Program M: independent implementation of a static-order search with a mod-16 coset condition, for the projection
// formulation of a t-fold blocking set B, |B| = N, in PG(2,16) whose longest secant L_inf has excess E.
// Input: domain file of mkdom2.py ("DIR d k inB" + k vectors of 16 excesses, indexed by intercept c).
// Directions d = 0..15: lines y = d x + c; d = 16: lines x = c. Field F16 = F2[z]/(z^4+z+1) (same labels as the lists).
// The 17 excess vectors give p(Q) = sum_d v_d(c_d(Q)); a solution needs p(Q) in {S0, S1} for every affine Q,
// S0 = N - 17t, S1 = S0 + 16. In particular p = S0 (mod 16).
// Mod-16 condition: write v_d = v0_d + (v_d - v0_d); the ridge functions of the differences of the candidates of the
// directions not yet fixed span a Z/16-submodule M_j of (Z/16)^256, computed here in Howell form (own code, no
// annihilators). After fixing ord[0..j-1], S0 - p - sum_{remaining} ridge(v0) must lie in M_j; candidates for ord[j-1]
// are looked up by the canonical coset representative (normal form) of their ridge function modulo M_j.
// Also: capacity feasibility at every point and an exact line-count rule on the lines of fixed directions.
// Order: directions in B with more than one candidate by decreasing index, then directions in B with one candidate,
// then the directions outside B. Normalisation (different from programs A, B, L): the first two directions of this
// order; the first keeps the lexicographically LARGEST vector of each orbit under c -> l c + b, the second under
// c -> c + b (HOM=1: only the first, under c -> l c).
// HOM=1: only homotheties c -> l c on the first direction (when translations are already used).
// usage: [HOM=1] [SURV=file] [TYPES=file] [OUTFIRST=1] [NONORM=1] [PROGRESS=k] searchM dom t N E
// OUTFIRST: order = two normalised directions in B, then the directions outside B, then the other directions in B.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define ND 17
#define NP 256
static int gmul(int a,int b){ int r=0; for(int i=0;i<4;i++) if(b>>i&1) r^=a<<i; for(int i=7;i>=4;i--) if(r>>i&1) r^=0x13<<(i-4); return r; }
static int T,N,E,S0,S1, K[ND], IB[ND]; static uint8_t *V[ND];
static int LOF[ND][NP], LPTS[ND][16][16];
static int ord[ND];
// ---- Howell form over Z/16 ----
typedef struct { int n; int piv[NP]; int val[NP]; uint8_t row[NP][NP]; int at[NP]; } HF; // at[c] = row index with pivot c or -1
static int v2(int a){ a&=15; if(!a) return 4; int k=0; while(!(a&1)){a>>=1;k++;} return k; }
static int uinv(int u){ for(int x=1;x<16;x+=2) if(((u*x)&15)==1) return x; return -1; }
static void hf_init(HF*h){ h->n=0; for(int c=0;c<NP;c++) h->at[c]=-1; }
static int hf_insert(HF*h,const uint8_t*x0){ // returns 1 if the module changed
  uint8_t x[NP]; memcpy(x,x0,NP); int changed=0;
  for(;;){ int c=0; while(c<NP && !(x[c]&15)) c++; if(c==NP) return changed;
    int a=x[c]&15, v=v2(a); int u=uinv(a>>v); for(int i=0;i<NP;i++) x[i]=(x[i]*u)&15; // x[c] = 2^v
    int r=h->at[c];
    if(r<0){ r=h->n++; memcpy(h->row[r],x,NP); h->piv[r]=c; h->val[r]=v; h->at[c]=r; changed=1;
      if(v>0){ uint8_t y[NP]; for(int i=0;i<NP;i++) y[i]=(x[i]<<(4-v))&15; hf_insert(h,y); } return 1; }
    int w=h->val[r];
    if(v>=w){ int m=1<<(v-w); for(int i=0;i<NP;i++) x[i]=(x[i]-m*h->row[r][i])&15; continue; }
    // v < w: x becomes the pivot row of c, the old row is inserted again
    uint8_t old[NP]; memcpy(old,h->row[r],NP); memcpy(h->row[r],x,NP); h->val[r]=v; changed=1;
    if(v>0){ uint8_t y[NP]; for(int i=0;i<NP;i++) y[i]=(x[i]<<(4-v))&15; hf_insert(h,y); }
    memcpy(x,old,NP); }
}
static void hf_close(HF*h){ // insert 2^(4-v) row for all rows until nothing changes (Howell property)
  for(int it=0;;it++){ int ch=0; for(int r=0;r<h->n;r++){ int v=h->val[r]; if(!v) continue; uint8_t y[NP]; for(int i=0;i<NP;i++) y[i]=(h->row[r][i]<<(4-v))&15; ch|=hf_insert(h,y); } if(!ch) break; } }
static void hf_nf(const HF*h,uint8_t*x){ // canonical representative of x + M, in place (pivots in increasing column order)
  for(int c=0;c<NP;c++){ int r=h->at[c]; if(r<0) continue; int v=h->val[r]; int a=x[c]&15; int m=a>>v; if(!m) continue;
    for(int i=c;i<NP;i++) x[i]=(x[i]-m*h->row[r][i])&15; } }
static HF *H[ND+1]; // H[j] = Howell form of M_j (differences of directions ord[j..16])
static uint8_t *NFC[ND]; static int *SRT[ND]; // NFC[j]: normal forms modulo M_{j+1} of ridge(candidates of ord[j])
static uint8_t TGT[ND+1][NP]; // TGT[j] = S0 - sum_{d in ord[j..16]} ridge(v0_d)
static int cap[ND+1][NP]; static int P[NP]; static int ch[ND]; static long nodes[ND+2], sols;
// TYPES (optional): the multiset of the 17 excesses through an affine point of B must be the multiset of an allowed
// local pattern (file: one line per type, counts of the values 0..12, summing to 17). TM[v][n] = types with >= n entries v.
typedef unsigned __int128 u128; static int NTY=0; static u128 TM[13][18]; static u128 TMK[NP]; static unsigned char VC[NP][13];
// SURV (optional): file from survivors.py: the in-B profiles (P,H) and the allowed vectors of their counts (counting
// argument). The counts of the profiles of the fixed directions in B must stay below some allowed vector.
static int NPR=0, PRP[64], PRH[64], NSV=0; static unsigned char (*SV)[64]; static int *PID[ND]; static int PCNT[64];
static int surv_ok(void){ for(int i=0;i<NSV;i++){ int ok=1; for(int p=0;p<NPR;p++) if(PCNT[p]>SV[i][p]){ ok=0; break; } if(ok) return 1; } return 0; }
static int needc(int d,int e){ return e + (IB[d]? T-1 : T); }
static int cmpj; static int cmpc(const void*a,const void*b){ return memcmp(NFC[cmpj]+(size_t)NP**(const int*)a, NFC[cmpj]+(size_t)NP**(const int*)b, NP); }
static int feasible(int j){
  for(int q=0;q<NP;q++){ int p=P[q], r=cap[j][q]; if(!((p<=S0 && p+r>=S0) || (p<=S1 && p+r>=S1 && (!NTY || TMK[q])))) return 0; }
  for(int i=0;i<j;i++){ int d=ord[i]; for(int c=0;c<16;c++){ int need=needc(d,V[d][16*ch[i]+c]), sure=0, poss=0;
      for(int k=0;k<16;k++){ int q=LPTS[d][c][k]; int p=P[q], r=cap[j][q]; if(p>S0) sure++; if(p<=S1 && p+r>=S1 && (!NTY || TMK[q])) poss++; }
      if(sure>need || poss<need) return 0; } }
  return 1; }
static void dfs(int j){
  if(j==ND){ for(int q=0;q<NP;q++) if(P[q]!=S0 && P[q]!=S1) return;
    if(NTY) for(int q=0;q<NP;q++) if(P[q]==S1 && !TMK[q]) return;
    for(int i=0;i<ND;i++){ int d=ord[i]; for(int c=0;c<16;c++){ int n=0; for(int k=0;k<16;k++) if(P[LPTS[d][c][k]]==S1) n++; if(n!=needc(d,V[d][16*ch[i]+c])) { fprintf(stderr,"line count mismatch\n"); return; } } }
    sols++; printf("SOLUTION"); for(int i=0;i<ND;i++){ printf(" |%d:",ord[i]); for(int c=0;c<16;c++) printf("%d",V[ord[i]][16*ch[i]+c]); } printf("\n"); fflush(stdout); return; }
  int d=ord[j]; int lo=0, hi=K[d];
  if(j<ND-1){ // ridge(v) == TGT[j+1] - P  (mod M_{j+1})
    uint8_t t[NP]; for(int q=0;q<NP;q++) t[q]=(TGT[j+1][q]-P[q])&15; hf_nf(H[j+1],t);
    int a=0,b=K[d]; while(a<b){ int m=(a+b)/2; if(memcmp(NFC[j]+(size_t)NP*SRT[j][m],t,NP)<0) a=m+1; else b=m; } lo=a;
    b=K[d]; while(a<b){ int m=(a+b)/2; if(memcmp(NFC[j]+(size_t)NP*SRT[j][m],t,NP)<=0) a=m+1; else b=m; } hi=a; }
  for(int s=lo;s<hi;s++){ int k = j<ND-1 ? SRT[j][s] : s; const uint8_t*v=V[d]+16*k;
    u128 savm[NP]; if(NTY) memcpy(savm,TMK,sizeof savm);
    for(int q=0;q<NP;q++){ int x=v[LOF[d][q]]; P[q]+=x; if(NTY){ VC[q][x]++; TMK[q]&=TM[x][VC[q][x]]; } }
    ch[j]=k; nodes[j+1]++;
    int pid = (NSV && IB[d]) ? PID[d][k] : -1; if(pid>=0) PCNT[pid]++;
    if((pid<0 || surv_ok()) && feasible(j+1)) dfs(j+1);
    if(pid>=0) PCNT[pid]--;
    for(int q=0;q<NP;q++){ int x=v[LOF[d][q]]; P[q]-=x; if(NTY) VC[q][x]--; }
    if(NTY) memcpy(TMK,savm,sizeof savm);
    if(getenv("PROGRESS") && j<=atoi(getenv("PROGRESS"))){ fprintf(stderr,"progress depth %d: %d/%d nodes",j,s-lo+1,hi-lo); for(int z=0;z<=ND;z++) fprintf(stderr," %ld",nodes[z]); fprintf(stderr,"\n"); }
  } }
static void normalise(int d,int nl,int nb){ uint8_t*nv=malloc(16*(size_t)K[d]); int w=0;
  for(int k=0;k<K[d];k++){ const uint8_t*v=V[d]+16*k; int keep=1;
    for(int l=1;l<=nl;l++) for(int b=0;b<nb;b++){ uint8_t im[16]; for(int c=0;c<16;c++) im[gmul(l,c)^b]=v[c];
      int f=0; for(int i=0;i<K[d];i++) if(!memcmp(V[d]+16*i,im,16)){f=1;break;} if(!f){fprintf(stderr,"list of direction %d not closed\n",d); exit(2);}
      if(memcmp(im,v,16)>0) keep=0; }
    if(keep) memcpy(nv+16*(w++),v,16); }
  fprintf(stderr,"normalise direction %d: %d -> %d\n",d,K[d],w); V[d]=nv; K[d]=w; }
int main(int argc,char**argv){
  if(argc<5){ fprintf(stderr,"usage: searchM dom t N E\n"); return 1; }
  T=atoi(argv[2]); N=atoi(argv[3]); E=atoi(argv[4]); S0=N-17*T; S1=S0+16;
  for(int d=0;d<ND;d++){ int fill[16]={0}; for(int x=0;x<16;x++) for(int y=0;y<16;y++){ int c = d==16 ? x : (y^gmul(d,x)); int q=16*x+y; LOF[d][q]=c; LPTS[d][c][fill[c]++]=q; }
    for(int c=0;c<16;c++) if(fill[c]!=16){ fprintf(stderr,"geometry\n"); return 1; } }
  FILE*f=fopen(argv[1],"r"); if(!f){ perror(argv[1]); return 1; } char tag[8]; int nb=0;
  for(int d=0;d<ND;d++){ int dd; if(fscanf(f,"%7s %d %d %d",tag,&dd,&K[d],&IB[d])!=4 || strcmp(tag,"DIR") || dd!=d){ fprintf(stderr,"format\n"); return 1; }
    V[d]=malloc(16*(size_t)K[d]); for(long i=0;i<16L*K[d];i++){ int x; if(fscanf(f,"%d",&x)!=1) return 1; if(x<0||x>E){ fprintf(stderr,"range\n"); return 1; } V[d][i]=x; }
    for(int k=0;k<K[d];k++){ int s=0; for(int c=0;c<16;c++) s+=V[d][16*k+c]; if(s!=(IB[d]? S1-E : S0-E)){ fprintf(stderr,"sum\n"); return 1; } }
    nb+=IB[d]; }
  fclose(f); if(nb!=T+E){ fprintf(stderr,"number of directions in B\n"); return 1; }
  // order: directions in B by decreasing index, then the others by decreasing index
  // directions in B with more than one candidate first (they carry the normalisation), then directions in B with a
  // single candidate, then the directions outside B; each group by decreasing index
  int n=0; for(int d=ND-1;d>=0;d--) if(IB[d] && K[d]>1) ord[n++]=d; for(int d=ND-1;d>=0;d--) if(IB[d] && K[d]==1) ord[n++]=d;
  for(int d=ND-1;d>=0;d--) if(!IB[d]) ord[n++]=d;
  if(getenv("OUTFIRST")){ // keep the first two directions in B, then the directions outside B, then the rest of B
    int o2[ND], m=0; o2[m++]=ord[0]; o2[m++]=ord[1]; for(int i=0;i<ND;i++) if(!IB[ord[i]]) o2[m++]=ord[i];
    for(int i=2;i<ND;i++) if(IB[ord[i]]) o2[m++]=ord[i]; memcpy(ord,o2,sizeof ord); }
  if(getenv("HOM")){ normalise(ord[0],15,1); } else if(!getenv("NONORM")){ normalise(ord[0],15,16); normalise(ord[1],1,16); }
  // modules
  for(int j=0;j<=ND;j++){ H[j]=malloc(sizeof(HF)); hf_init(H[j]); }
  for(int j=ND-1;j>=1;j--){ memcpy(H[j],H[j+1],sizeof(HF)); int d=ord[j]; uint8_t x[NP];
    for(int k=1;k<K[d];k++){ for(int q=0;q<NP;q++) x[q]=(V[d][16*k+LOF[d][q]]-V[d][LOF[d][q]])&15; hf_insert(H[j],x); }
    hf_close(H[j]); }
  // self-test of the normal form: random elements of M_j have normal form 0, and NF(x+m) = NF(x)
  srand(12345);
  for(int j=1;j<ND;j++) for(int rep=0;rep<20;rep++){ uint8_t m[NP]={0}, x[NP], y[NP];
      for(int i=j;i<ND;i++){ int d=ord[i]; for(int s=0;s<4;s++){ int k=rand()%K[d]; int c=rand()%16; for(int q=0;q<NP;q++) m[q]=(m[q]+c*(V[d][16*k+LOF[d][q]]-V[d][LOF[d][q]]))&15; } }
      for(int q=0;q<NP;q++){ x[q]=rand()&15; y[q]=(x[q]+m[q])&15; }
      uint8_t z[NP]; memcpy(z,m,NP); hf_nf(H[j],z); for(int q=0;q<NP;q++) if(z[q]){ fprintf(stderr,"self-test failed (member)\n"); return 3; }
      hf_nf(H[j],x); hf_nf(H[j],y); if(memcmp(x,y,NP)){ fprintf(stderr,"self-test failed (coset)\n"); return 3; } }
  // targets and candidate normal forms
  for(int j=0;j<=ND;j++){ for(int q=0;q<NP;q++){ int s=S0; for(int i=j;i<ND;i++){ int d=ord[i]; s-=V[d][LOF[d][q]]; } TGT[j][q]=s&15; } }
  // condition after fixing ord[0..j]: sum_{i<=j} ridge(v_i) - TGT[j+1] in M_{j+1}; so NF(ridge(v_j)) = NF(TGT[j+1] - P)
  for(int j=0;j<ND-1;j++){ int d=ord[j]; NFC[j]=malloc((size_t)NP*K[d]); SRT[j]=malloc(sizeof(int)*K[d]);
    for(int k=0;k<K[d];k++){ uint8_t*x=NFC[j]+(size_t)NP*k; for(int q=0;q<NP;q++) x[q]=V[d][16*k+LOF[d][q]]; hf_nf(H[j+1],x); SRT[j][k]=k; }
    cmpj=j; qsort(SRT[j],K[d],sizeof(int),cmpc); }
  for(int q=0;q<NP;q++) cap[ND][q]=0;
  for(int i=ND-1;i>=0;i--){ int d=ord[i]; int mx[16]={0}; for(int k=0;k<K[d];k++) for(int c=0;c<16;c++) if(V[d][16*k+c]>mx[c]) mx[c]=V[d][16*k+c];
    for(int q=0;q<NP;q++) cap[i][q]=cap[i+1][q]+mx[LOF[d][q]]; }
  fprintf(stderr,"order:"); for(int i=0;i<ND;i++) fprintf(stderr," %d(%d)",ord[i],K[ord[i]]); fprintf(stderr,"\nmodule pivots per depth:");
  for(int j=1;j<ND;j++){ fprintf(stderr," %d",H[j]->n); } fprintf(stderr,"\n");
  if(getenv("TYPES")){ FILE*tf=fopen(getenv("TYPES"),"r"); int ty[128][13]; int x;
    while(fscanf(tf,"%d",&x)==1){ ty[NTY][0]=x; int sm=x; for(int v=1;v<13;v++){ if(fscanf(tf,"%d",&ty[NTY][v])!=1) return 1; sm+=ty[NTY][v]; } if(sm!=17){ fprintf(stderr,"bad type\n"); return 1; } if(++NTY>128){ fprintf(stderr,"too many types\n"); return 1; } }
    fclose(tf); for(int v=0;v<13;v++) for(int n=0;n<18;n++){ u128 m=0; for(int i=0;i<NTY;i++) if(ty[i][v]>=n) m|=((u128)1)<<i; TM[v][n]=m; }
    if(E>12){ fprintf(stderr,"TYPES needs E<=12\n"); return 1; }
    for(int q=0;q<NP;q++){ TMK[q]=~(u128)0; memset(VC[q],0,13); } fprintf(stderr,"types: %d\n",NTY); }
  if(getenv("SURV")){ FILE*sf=fopen(getenv("SURV"),"r"); char w[16]; if(fscanf(sf,"%15s %d",w,&NPR)!=2||strcmp(w,"PROFILES")) return 1;
    for(int p=0;p<NPR;p++) if(fscanf(sf,"%d %d",&PRP[p],&PRH[p])!=2) return 1;
    if(fscanf(sf,"%15s %d",w,&NSV)!=2||strcmp(w,"VECTORS")) return 1; SV=malloc(64*(size_t)(NSV+1));
    for(int i=0;i<NSV;i++){ int sm=0; for(int p=0;p<NPR;p++){ int x; if(fscanf(sf,"%d",&x)!=1) return 1; SV[i][p]=x; sm+=x; } if(sm!=T+E){ fprintf(stderr,"surv sum\n"); return 1; } }
    fclose(sf);
    for(int d=0;d<ND;d++){ PID[d]=malloc(sizeof(int)*K[d]); for(int k=0;k<K[d];k++){ int P2=0,H2=0; for(int c=0;c<16;c++){ int kk=V[d][16*k+c]+(IB[d]?T-1:T); P2+=kk*(kk-1); if(kk>H2) H2=kk; }
        PID[d][k]=-1; for(int p=0;p<NPR;p++) if(PRP[p]==P2&&PRH[p]==H2) PID[d][k]=p;
        if(IB[d] && PID[d][k]<0){ fprintf(stderr,"profile of a candidate not in SURV file\n"); return 1; } } }
    if(NSV==0){ printf("nodes per depth: 1\nsolutions 0 (no allowed profile vector)\n"); return 0; }
    fprintf(stderr,"surv: %d profiles, %d vectors\n",NPR,NSV); }
  memset(P,0,sizeof P); nodes[0]=1; if(feasible(0)) dfs(0);
  printf("nodes per depth:"); for(int i=0;i<=ND;i++) printf(" %ld",nodes[i]); printf("\nsolutions %ld\n",sols); return 0; }
