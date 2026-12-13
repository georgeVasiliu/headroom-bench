#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define N 23
static signed char A[N][N], bestA[N][N];
static double inv[N][N], detv, bestdet;
static uint64_t rngstate = 88172645463325252ULL;
static inline uint64_t xr(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }
static inline int rnd(int m){ return (int)(xr()% (uint64_t)m); }

static void compute_inv(void){
  double M[N][N], W[N][N];
  int i,j,k;
  for(i=0;i<N;i++)for(j=0;j<N;j++){M[i][j]=(double)A[i][j]; W[i][j]=(i==j)?1.0:0.0;}
  double det=1.0;
  for(k=0;k<N;k++){
    int p=k; double mx=fabs(M[k][k]);
    for(i=k+1;i<N;i++) if(fabs(M[i][k])>mx){mx=fabs(M[i][k]);p=i;}
    if(mx<1e-10){ detv=0.0; memset(inv,0,sizeof(inv)); return; }
    if(p!=k){ for(j=0;j<N;j++){double t=M[k][j];M[k][j]=M[p][j];M[p][j]=t; t=W[k][j];W[k][j]=W[p][j];W[p][j]=t;} det=-det; }
    double piv=M[k][k];
    det*=piv;
    for(j=0;j<N;j++){M[k][j]/=piv; W[k][j]/=piv;}
    for(i=0;i<N;i++) if(i!=k){ double f=M[i][k]; if(f!=0.0){ for(j=0;j<N;j++){M[i][j]-=f*M[k][j]; W[i][j]-=f*W[k][j];} } }
  }
  detv=det;
  memcpy(inv,W,sizeof(W));
}

static void apply_flip(int i,int j){
  int a,b,k;
  double delta = -2.0*(double)A[i][j];
  double r = 1.0 + delta*inv[j][i];
  double col[N], row[N];
  for(k=0;k<N;k++){ col[k]=inv[k][i]; row[k]=inv[j][k]; }
  for(a=0;a<N;a++) for(b=0;b<N;b++) inv[a][b] -= delta*col[a]*row[b]/r;
  detv *= r;
  A[i][j] = -A[i][j];
}

static int climb_singles(void){
  int i,j,bi=-1,bj=-1; double bestrat=1.0+1e-12;
  double adet = fabs(detv);
  for(i=0;i<N;i++) for(j=0;j<N;j++) if(i!=j){
    double delta = -2.0*(double)A[i][j];
    double r = 1.0 + delta*inv[j][i];
    double nd = fabs(detv*r);
    if(nd > adet*bestrat){ bestrat = nd/adet; bi=i; bj=j; }
  }
  if(bi<0) return 0;
  apply_flip(bi,bj);
  return 1;
}

static int climb_pairs(void){
  int i1,j1,i2,j2,bi=-1,bj=-1,bk=-1,bl=-1;
  double bestrat=1.0+1e-12;
  for(i1=0;i1<N;i1++) for(j1=0;j1<N;j1++){ if(i1==j1) continue;
    double d1 = -2.0*(double)A[i1][j1];
    double invj1i1 = inv[j1][i1];
    double m11 = 1.0 + d1*invj1i1;
    for(i2=0;i2<N;i2++){
      if(i2==i1) continue;
      double m12base = inv[j1][i2];
      for(j2=0;j2<N;j2++){
        if(i2==j2) continue;
        if(j2==j1) continue;
        double d2 = -2.0*(double)A[i2][j2];
        double m12 = d2*m12base;
        double m21 = d1*inv[j2][i1];
        double m22 = 1.0 + d2*inv[j2][i2];
        double rr = fabs(m11*m22 - m12*m21);
        if(rr > bestrat){ bestrat=rr; bi=i1;bj=j1;bk=i2;bl=j2; }
      }
    }
  }
  if(bi<0) return 0;
  apply_flip(bi,bj);
  apply_flip(bk,bl);
  return 1;
}

static void random_init(void){
  int i,j;
  for(i=0;i<N;i++) for(j=0;j<N;j++) A[i][j] = (i==j)?0:(rnd(2)?1:-1);
}

static void save_mat(signed char (*M)[N], const char*fn){
  FILE*f=fopen(fn,"w");
  int i,j;
  for(i=0;i<N;i++){ for(j=0;j<N;j++){ if(j) fputc(' ',f); if(M[i][j]==0) fputc('0',f); else if(M[i][j]>0) fputc('1',f); else { fputc('-',f); fputc('1',f);} } fputc('\n',f); }
  fclose(f);
}

static void copy_to_best(void){ memcpy(bestA,A,sizeof(A)); bestdet=fabs(detv); }

int main(int argc,char**argv){
  double tlimit = (argc>1)?atof(argv[1]):20.0;
  unsigned seed = (argc>2)?(unsigned)atoi(argv[2]):(unsigned)time(NULL);
  rngstate ^= (uint64_t)seed*2654435761u + 12345u;
  for(int z=0;z<10;z++) xr();
  clock_t t0=clock();
  bestdet=0;
  long long iters=0, restarts=0;
  while(1){
    if((double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) break;
    random_init();
    compute_inv();
    restarts++;
    while(1){
      if((double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) break;
      if(fabs(detv)>bestdet){ copy_to_best(); }
      while(climb_singles()) iters++;
      if(fabs(detv)>bestdet){ copy_to_best(); }
      if(climb_pairs()) { iters++; continue; }
      /* local optimum reached: kick */
      int k = 2 + rnd(6);
      for(int t=0;t<k;t++){ int i=rnd(N), j=rnd(N); if(i==j) continue; apply_flip(i,j); }
      compute_inv();
    }
    if(fabs(detv)>bestdet) copy_to_best();
  }
  /* final polish on best */
  memcpy(A,bestA,sizeof(A));
  compute_inv();
  while(climb_singles()) iters++;
  while(climb_pairs()) iters++;
  while(climb_singles()) iters++;
  if(fabs(detv)>bestdet) copy_to_best();
  memcpy(A,bestA,sizeof(A));
  save_mat(A,"best.txt");
  printf("best=%.0f restarts=%lld iters=%lld\n",bestdet,restarts,iters);
  return 0;
}
