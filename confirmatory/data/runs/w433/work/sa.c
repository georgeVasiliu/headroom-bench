#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

#define N 20
static int L[N][N];
static int c2[N][N];
static long long total;
static unsigned long long rs;
static inline unsigned rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>11); }
static inline double rndf(){ return (rnd()&0xFFFFFF)/(double)0x1000000; }

static int pos[N];
static int c2p(int i,int j){
  for(int c=0;c<N;c++) pos[L[i][c]]=c;
  int cnt=0;
  for(int c=0;c<N;c++){ int d=pos[L[j][c]]; if(d>c && pos[L[j][d]]==c) cnt++; }
  return cnt;
}
static void recompute_all(){
  total=0;
  for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){ c2[i][j]=c2p(i,j); total+=c2[i][j]; }
}

static int tau[N], cyc[N][N], cycLen[N], ncyc;

static void build_tau(int i,int j){
  for(int c=0;c<N;c++) pos[L[i][c]]=c;
  for(int c=0;c<N;c++) tau[c]=pos[L[j][c]];
  char seen[N]; memset(seen,0,N);
  ncyc=0;
  for(int c=0;c<N;c++) if(!seen[c]){
    int len=0,x=c; while(!seen[x]){ seen[x]=1; cyc[ncyc][len++]=x; x=tau[x]; }
    cycLen[ncyc]=len; ncyc++;
  }
}

static int cols[N], ncols;

int main(int argc,char**argv){
  rs = argc>1? strtoull(argv[1],0,10) : 88172645463325252ULL;
  if(!rs) rs=1;
  long long iters = argc>2? atoll(argv[2]) : 100000000LL;
  double T0 = argc>3? atof(argv[3]) : 2.0;
  double T1 = argc>4? atof(argv[4]) : 0.02;
  // init: cyclic latin square
  for(int i=0;i<N;i++)for(int j=0;j<N;j++) L[i][j]=(i+j)%N;
  // randomize by symbol perm, col perm, row perm
  int perm[N];
  for(int i=0;i<N;i++) perm[i]=i;
  for(int i=N-1;i>0;i--){ int k=rnd()%(i+1); int t=perm[i];perm[i]=perm[k];perm[k]=t; }
  for(int i=0;i<N;i++)for(int j=0;j<N;j++) L[i][j]=perm[L[i][j]];
  for(int i=0;i<N;i++) perm[i]=i;
  for(int i=N-1;i>0;i--){ int k=rnd()%(i+1); int t=perm[i];perm[i]=perm[k];perm[k]=t; }
  int T[N][N];
  for(int i=0;i<N;i++)for(int j=0;j<N;j++) T[i][j]=L[i][perm[j]];
  memcpy(L,T,sizeof(T));
  recompute_all();
  long long best=total; int bestL[N][N]; memcpy(bestL,L,sizeof(L));
  long long start=total;
  for(long long it=0; it<iters; it++){
    double frac = (double)it/(double)iters;
    double T = T0*pow(T1/T0, frac);
    int i = rnd()%N, j = rnd()%N; if(i==j) continue;
    build_tau(i,j);
    // choose random subset of cycles
    ncols=0;
    int mode = rnd()%3;
    if(mode==0){ // single cycle
      int k=rnd()%ncyc; for(int t=0;t<cycLen[k];t++) cols[ncols++]=cyc[k][t];
    } else if(mode==1){ // each cycle with prob 1/2
      for(int k=0;k<ncyc;k++) if(rnd()&1) for(int t=0;t<cycLen[k];t++) cols[ncols++]=cyc[k][t];
    } else { // all cycles
      for(int k=0;k<ncyc;k++) for(int t=0;t<cycLen[k];t++) cols[ncols++]=cyc[k][t];
    }
    if(ncols==0||ncols==N) continue;
    for(int t=0;t<ncols;t++){ int c=cols[t]; int tmp=L[i][c]; L[i][c]=L[j][c]; L[j][c]=tmp; }
    long long old=0, nw=0;
    for(int k=0;k<N;k++){ if(k==i||k==j) continue; int a=i<k?i:k,b=i<k?k:i; old+=c2[a][b]; }
    for(int k=0;k<N;k++){ if(k==i||k==j) continue; int a=j<k?j:k,b=j<k?k:j; old+=c2[a][b]; }
    // compute new values
    int nv1[N], nv2[N];
    for(int k=0;k<N;k++){ if(k==i||k==j) continue; nv1[k]=c2p(i,k); nv2[k]=c2p(j,k); }
    for(int k=0;k<N;k++){ if(k==i||k==j) continue; nw+=nv1[k]+nv2[k]; }
    long long delta = nw-old;
    double Tt = T<0.001?0.001:T;
    if(delta>=0 || rndf() < exp((double)delta/Tt)){
      total += delta;
      for(int k=0;k<N;k++){ if(k==i||k==j) continue; if(i<k) c2[i][k]=nv1[k]; else c2[k][i]=nv1[k]; }
      for(int k=0;k<N;k++){ if(k==i||k==j) continue; if(j<k) c2[j][k]=nv2[k]; else c2[k][j]=nv2[k]; }
      if(total>best){ best=total; memcpy(bestL,L,sizeof(L)); }
    } else {
      for(int t=0;t<ncols;t++){ int c=cols[t]; int tmp=L[i][c]; L[i][c]=L[j][c]; L[j][c]=tmp; }
    }
  }
  fprintf(stderr,"start %lld best %lld\n",start,best);
  for(int i=0;i<N;i++){ for(int j=0;j<N;j++){ printf("%d",bestL[i][j]); if(j<N-1) printf(" "); } printf("\n"); }
  return 0;
}
