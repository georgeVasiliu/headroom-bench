#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#ifndef N
#define N 20
#endif
typedef unsigned char u8;

static u8 L[N][N];
static int pc[N][N];
static unsigned long long rs;
static long S;

static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rn(int n){ return (int)(xr()%(unsigned long long)n); }
static inline double rd(void){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }

static inline int paircnt(const u8*a,const u8*b){
  int p[N];
  for(int c=0;c<N;c++) p[a[c]]=b[c];
  int cnt=0;
  for(int x=0;x<N;x++){int y=p[x]; if(y>x&&p[y]==x)cnt++;}
  return cnt;
}
static long recompute(void){
  long s=0;
  for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){int v=paircnt(L[i],L[j]); pc[i][j]=v; pc[j][i]=v; s+=v;}
  return s;
}
static void transpose(void){
  for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){u8 t=L[i][j];L[i][j]=L[j][i];L[j][i]=t;}
}
static void write_sol(const char*path){
  FILE*f=fopen(path,"w"); if(!f) return;
  for(int i=0;i<N;i++) for(int j=0;j<N;j++) fprintf(f,"%d%c",(int)L[i][j], j==N-1?'\n':' ');
  fclose(f);
}
static int read_sol(const char*path){
  FILE*f=fopen(path,"r"); if(!f) return 0;
  for(int i=0;i<N;i++)for(int j=0;j<N;j++){int v; if(fscanf(f,"%d",&v)!=1){fclose(f);return 0;} L[i][j]=(u8)v;}
  fclose(f); return 1;
}

/* ---- group table seeds ---- */
static void seed_dihedral(void){ /* order 2m, m=N/2 */
  int m=N/2;
  for(int i=0;i<N;i++)for(int j=0;j<N;j++){
    int k1=i%m,m1=i/m,k2=j%m,m2=j/m;
    int k = m1? ((k1-k2)%m+m)%m : (k1+k2)%m;
    L[i][j]=(u8)(k+m*((m1+m2)%2));
  }
}
static void seed_cyclic(void){ for(int i=0;i<N;i++)for(int j=0;j<N;j++) L[i][j]=(u8)((i+j)%N); }

static void scramble(int iters){
  for(int it=0; it<iters; it++){
    int r1=rn(N), r2=rn(N); if(r1==r2) continue;
    int pos1[N], p[N], vis[N];
    for(int c=0;c<N;c++) pos1[L[r1][c]]=c;
    for(int s=0;s<N;s++) p[s]=L[r2][pos1[s]];
    memset(vis,0,sizeof vis);
    int cs[N][N], clen[N], nc=0;
    for(int s=0;s<N;s++) if(!vis[s]){
      int len=0,t=s; while(!vis[t]){vis[t]=1;cs[nc][len++]=t;t=p[t];}
      if(len>=2){clen[nc]=len;nc++;}
    }
    if(!nc) continue;
    int sel[N]; int any=0;
    for(int k=0;k<nc;k++){ sel[k]=rn(2); any|=sel[k]; }
    if(!any) sel[rn(nc)]=1;
    for(int k=0;k<nc;k++) if(sel[k]) for(int t=0;t<clen[k];t++){
      int c=pos1[cs[k][t]];
      u8 tmp=L[r1][c]; L[r1][c]=L[r2][c]; L[r2][c]=tmp;
    }
  }
}

/* move A: swap rows r1,r2 on union of cycles */
static void moveA(double T){
  int r1=rn(N), r2=rn(N); if(r1==r2) return;
  int pos1[N], p[N];
  for(int c=0;c<N;c++) pos1[L[r1][c]]=c;
  for(int s=0;s<N;s++) p[s]=L[r2][pos1[s]];
  int vis[N]; memset(vis,0,sizeof vis);
  int cs[N][N], clen[N], nc=0;
  for(int s=0;s<N;s++) if(!vis[s]){
    int len=0,t=s; while(!vis[t]){vis[t]=1;cs[nc][len++]=t;t=p[t];}
    if(len>=2){clen[nc]=len;nc++;}
  }
  if(!nc) return;
  int sel[N];
  int mode=rn(4);
  if(mode==0){ memset(sel,0,sizeof sel); sel[rn(nc)]=1; }
  else if(mode==1){ int any=0; for(int k=0;k<nc;k++){sel[k]=rn(2);any|=sel[k];} if(!any) sel[rn(nc)]=1; }
  else { for(int k=0;k<nc;k++) sel[k]=1; }
  u8 n1[N], n2[N];
  memcpy(n1,L[r1],N); memcpy(n2,L[r2],N);
  for(int k=0;k<nc;k++) if(sel[k]) for(int t=0;t<clen[k];t++){
    int c=pos1[cs[k][t]];
    n1[c]=L[r2][c]; n2[c]=L[r1][c];
  }
  long delta=0;
  for(int r=0;r<N;r++){
    if(r==r1||r==r2) continue;
    delta += paircnt(n1,L[r])+paircnt(n2,L[r]) - pc[r1][r] - pc[r2][r];
  }
  if(delta>=0 || rd()<exp((double)delta/T)){
    memcpy(L[r1],n1,N); memcpy(L[r2],n2,N);
    for(int r=0;r<N;r++){
      if(r==r1||r==r2) continue;
      int v=paircnt(L[r1],L[r]); pc[r1][r]=v; pc[r][r1]=v;
      v=paircnt(L[r2],L[r]); pc[r2][r]=v; pc[r][r2]=v;
    }
    S+=delta;
  }
}

/* move B: swap two entries within one row (validity-checked) */
static unsigned colmask[N];
static void build_colmask(void){
  for(int c=0;c<N;c++){ unsigned m=0; for(int r=0;r<N;r++) m|=1u<<L[r][c]; colmask[c]=m; }
}
static void moveB(double T){
  int r=rn(N), c1=rn(N), c2=rn(N); if(c1==c2) return;
  int x=L[r][c1], y=L[r][c2];
  if(colmask[c1]>>y & 1u) return;
  if(colmask[c2]>>x & 1u) return;
  u8 n[N]; memcpy(n,L[r],N); n[c1]=(u8)y; n[c2]=(u8)x;
  long delta=0;
  for(int r2=0;r2<N;r2++){ if(r2==r) continue; delta += paircnt(n,L[r2]) - pc[r][r2]; }
  if(delta>=0 || rd()<exp((double)delta/T)){
    L[r][c1]=(u8)y; L[r][c2]=(u8)x;
    colmask[c1]&=~(1u<<x); colmask[c1]|=1u<<y;
    colmask[c2]&=~(1u<<y); colmask[c2]|=1u<<x;
    for(int r2=0;r2<N;r2++){ if(r2==r) continue; int v=paircnt(L[r],L[r2]); pc[r][r2]=v; pc[r2][r]=v; }
    S+=delta;
  }
}

int main(int argc,char**argv){
  double tlimit = argc>1? atof(argv[1]) : 10.0;
  rs = argc>2? strtoull(argv[2],0,10) : 88172645463325252ULL;
  const char*out = argc>3? argv[3] : "/work/best.txt";
  int mode = argc>4? atoi(argv[4]) : 0; /* 0: dihedral seeds, 1: random, 2: from file out */
  if(rs==0) rs=12345;
  clock_t t0=clock();
  long best=-1; long long iters=0;
  double elapsed;

  /* report seeds */
  seed_dihedral(); S=recompute(); printf("dihedral seed %ld\n",S); fflush(stdout);
  if(S>best){best=S; write_sol(out);}
  seed_cyclic(); S=recompute(); printf("cyclic seed %ld\n",S); fflush(stdout);
  if(S>best){best=S; write_sol(out);}

  int round=0;
  while(1){
    elapsed=(double)(clock()-t0)/CLOCKS_PER_SEC; if(elapsed>tlimit) break;
    round++;
    int startbest = (round%3==0) && best>0;
    if(startbest){ if(!read_sol(out)) seed_dihedral(); scramble(50+rn(400)); }
    else { seed_dihedral(); scramble(500+rn(3000)); }
    S=recompute(); build_colmask();
    double T0=1.6, T1=0.08;
    int steps=60000;
    for(int st=0; st<steps; st++){
      double frac=(double)st/steps;
      double T=T0*pow(T1/T0,frac);
      int m=rn(10);
      if(m<4) moveA(T); else moveB(T);
      iters++;
      if((st&127)==127){ transpose(); S=recompute(); build_colmask(); }
      if(1){ long rr=recompute(); if(rr!=S){printf("MISMATCH S=%ld rec=%ld\n",S,rr); exit(1);} } if(S>best){ best=S; write_sol(out);
        elapsed=(double)(clock()-t0)/CLOCKS_PER_SEC;
        printf("round %d step %d best %ld (t=%.1f)\n",round,st,best,elapsed); fflush(stdout);
      }
      if((st&255)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) break;
    }
  }
  printf("FINAL best %ld iters %lld\n",best,iters);
  return 0;
}
