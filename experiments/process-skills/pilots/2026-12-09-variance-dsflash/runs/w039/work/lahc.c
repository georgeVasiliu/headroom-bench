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
static inline double rnd01(void){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }

#define NF (22*21)
static int FI[NF], FJ[NF], NFREE;

static void build_free(void){
  int i,j; NFREE=0;
  for(i=1;i<N;i++) for(j=1;j<N;j++) if(i!=j){ FI[NFREE]=i; FJ[NFREE]=j; NFREE++; }
}

static int compute_inv(void){
  double M[N][N], W[N][N];
  int i,j,k;
  for(i=0;i<N;i++)for(j=0;j<N;j++){M[i][j]=(double)A[i][j]; W[i][j]=(i==j)?1.0:0.0;}
  double det=1.0;
  for(k=0;k<N;k++){
    int p=k; double mx=fabs(M[k][k]);
    for(i=k+1;i<N;i++) if(fabs(M[i][k])>mx){mx=fabs(M[i][k]);p=i;}
    if(mx<1e-10){ detv=0.0; memset(inv,0,sizeof(inv)); return 0; }
    if(p!=k){ for(j=0;j<N;j++){double t=M[k][j];M[k][j]=M[p][j];M[p][j]=t; t=W[k][j];W[k][j]=W[p][j];W[p][j]=t;} det=-det; }
    double piv=M[k][k];
    det*=piv;
    for(j=0;j<N;j++){M[k][j]/=piv; W[k][j]/=piv;}
    for(i=0;i<N;i++) if(i!=k){ double f=M[i][k]; if(f!=0.0){ for(j=0;j<N;j++){M[i][j]-=f*M[k][j]; W[i][j]-=f*W[k][j];} } }
  }
  detv=det;
  memcpy(inv,W,sizeof(W));
  return 1;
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
  int e,be=-1; double bestrat=1.0+1e-13;
  for(e=0;e<NFREE;e++){
    int i=FI[e], j=FJ[e];
    double r = 1.0 - 2.0*(double)A[i][j]*inv[j][i];
    double nd = fabs(r);
    if(nd > bestrat){ bestrat = nd; be=e; }
  }
  if(be<0) return 0;
  apply_flip(FI[be],FJ[be]);
  return 1;
}

static int climb_pairs(void){
  int e1,e2,be1=-1,be2=-1;
  double bestrat=1.0+1e-13;
  for(e1=0;e1<NFREE;e1++){
    int i1=FI[e1], j1=FJ[e1];
    double d1 = -2.0*(double)A[i1][j1];
    double m11 = 1.0 + d1*inv[j1][i1];
    for(e2=e1+1;e2<NFREE;e2++){
      int i2=FI[e2], j2=FJ[e2];
      double d2 = -2.0*(double)A[i2][j2];
      double m12 = d2*inv[j1][i2];
      double m21 = d1*inv[j2][i1];
      double m22 = 1.0 + d2*inv[j2][i2];
      double rr = fabs(m11*m22 - m12*m21);
      if(rr > bestrat){ bestrat=rr; be1=e1; be2=e2; }
    }
  }
  if(be1<0) return 0;
  apply_flip(FI[be1],FJ[be1]);
  apply_flip(FI[be2],FJ[be2]);
  return 1;
}

static void descend(void){
  while(climb_singles());
  while(climb_pairs()){ while(climb_singles()); }
}

static void gauge_init_random(void){
  int i,j;
  for(i=0;i<N;i++) for(j=0;j<N;j++) A[i][j] = (i==j)?0:((i==0||j==0)?1:(rnd(2)?1:-1));
}

static void save_mat(signed char (*M)[N], const char*fn){
  FILE*f=fopen(fn,"w");
  int i,j;
  for(i=0;i<N;i++){ for(j=0;j<N;j++){ if(j) fputc(' ',f); if(M[i][j]==0) fputc('0',f); else if(M[i][j]>0) fputc('1',f); else { fputc('-',f); fputc('1',f);} } fputc('\n',f); }
  fclose(f);
}

static void copy_to_best(void){ memcpy(bestA,A,sizeof(A)); bestdet=fabs(detv); }

#define NTAB 4096
static double tab[NTAB];
static double tabT = -1.0;

static void build_tab(double T){
  for(int k=0;k<NTAB;k++){
    double nr = (k+0.5)/NTAB;
    tab[k] = pow(nr, 1.0/T);
  }
  tabT = T;
}


#define LMAX 20000
static double hist[LMAX];

int main(int argc,char**argv){
  double tlimit = (argc>1)?atof(argv[1]):20.0;
  int L = (argc>2)?atoi(argv[2]):3000;
  unsigned seed = (argc>3)?(unsigned)atoi(argv[3]):(unsigned)time(NULL);
  rngstate ^= (uint64_t)seed*2654435761u + 12345u;
  for(int z=0;z<10;z++) xr();
  build_free();
  clock_t t0=clock();
  gauge_init_random();
  {
    FILE*fp=fopen("seed.txt","r");
    if(fp){
      int v;
      for(int i=0;i<N;i++)for(int j=0;j<N;j++){ if(fscanf(fp,"%d",&v)!=1) v=0; A[i][j]=(signed char)v; }
      fclose(fp);
      for(int j=1;j<N;j++) if(A[0][j]<0){ for(int i=0;i<N;i++) A[i][j]=-A[i][j]; }
      for(int i=1;i<N;i++) if(A[i][0]<0){ for(int j=0;j<N;j++) A[i][j]=-A[i][j]; }
      for(int i=0;i<N;i++) A[i][i]=0;
    }
  }
  compute_inv();
  descend();
  copy_to_best();
  double cur=fabs(detv);
  for(int i=0;i<L;i++) hist[i]=cur;
  long long step=0; int idx=0;
  int tick=0;
  while(1){
    if((tick++ & 1023)==0){
      if((double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) break;
    }
    /* best single flip */
    int e,be=-1; double bestrat=1.0+1e-13;
    for(e=0;e<NFREE;e++){
      int i=FI[e], j=FJ[e];
      double r = 1.0 - 2.0*(double)A[i][j]*inv[j][i];
      double nd = fabs(r);
      if(nd > bestrat){ bestrat = nd; be=e; }
    }
    double newval = fabs(detv)*bestrat;
    if(newval >= hist[idx] || newval >= cur){
      apply_flip(FI[be],FJ[be]);
      cur = fabs(detv);
      if(cur>bestdet) copy_to_best();
    }
    if(cur > hist[idx]) hist[idx]=cur;
    idx++; if(idx>=L) idx=0;
    step++;
    if((step & 1023)==0) compute_inv();
  }
  memcpy(A,bestA,sizeof(A));
  compute_inv();
  descend();
  if(fabs(detv)>bestdet) copy_to_best();
  memcpy(A,bestA,sizeof(A));
  save_mat(A,"best.txt");
  printf("best=%.0f steps=%lld\n",bestdet,step);
  return 0;
}
