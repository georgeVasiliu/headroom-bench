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

int main(int argc,char**argv){
  double tlimit = (argc>1)?atof(argv[1]):20.0;
  double T0 = (argc>2)?atof(argv[2]):0.06;
  double T1 = (argc>3)?atof(argv[3]):0.003;
  unsigned seed = (argc>4)?(unsigned)atoi(argv[4]):(unsigned)time(NULL);
  double p2 = (argc>5)?atof(argv[5]):0.15; double p3 = (argc>6)?atof(argv[6]):0.02; int ncyc = (argc>7)?atoi(argv[7]):3;
  rngstate ^= (uint64_t)seed*2654435761u + 12345u;
  for(int z=0;z<10;z++) xr();
  build_free();
  clock_t t0=clock();
  bestdet=0;
  long long acc=0, tot=0;
  gauge_init_random();
  {
    FILE*fp=fopen("seed.txt","r");
    if(fp){
      int v;
      for(int i=0;i<N;i++)for(int j=0;j<N;j++){ if(fscanf(fp,"%d",&v)!=1) v=0; A[i][j]=(signed char)v; }
      fclose(fp);
      /* gauge-fix: make row0 and col0 all +1 by switching */
      for(int j=1;j<N;j++) if(A[0][j]<0){ for(int i=0;i<N;i++) A[i][j]=-A[i][j]; A[j][j]=0; }
      for(int i=1;i<N;i++) if(A[i][0]<0){ for(int j=0;j<N;j++) A[i][j]=-A[i][j]; A[i][i]=0; }
    }
  }
  compute_inv();
  descend();
  copy_to_best();
  long long since_recomp=0;
  int tick=0; int lastcyc=-1;
  while(1){
    if((tick++ & 0xFFFF)==0){
      double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el>tlimit) break;
      double f = el/tlimit;
      int cyc = (int)(f*ncyc); if(cyc>=ncyc) cyc=ncyc-1;
      double fl = f*ncyc - cyc;
      if(cyc!=lastcyc){ lastcyc=cyc; memcpy(A,bestA,sizeof(A)); compute_inv(); since_recomp=0; }
      double T = T0*pow(T1/T0, fl);
      build_tab(T);
    }
    tot++;
    if(rnd01()<p2){
      int e1=rnd(NFREE), e2=rnd(NFREE);
      if(e1==e2) continue;
      int i1=FI[e1],j1=FJ[e1],i2=FI[e2],j2=FJ[e2];
      double d1 = -2.0*(double)A[i1][j1];
      double d2 = -2.0*(double)A[i2][j2];
      double m11 = 1.0 + d1*inv[j1][i1];
      double m12 = d2*inv[j1][i2];
      double m21 = d1*inv[j2][i1];
      double m22 = 1.0 + d2*inv[j2][i2];
      double rr = m11*m22 - m12*m21;
      double nr = fabs(rr);
      if(nr > 1.0 || rnd01() < tab[(int)(nr*(NTAB-1))]){
        apply_flip(i1,j1); apply_flip(i2,j2);
        acc++; since_recomp+=2;
        if(fabs(detv)>bestdet) copy_to_best();
      }
    } else if(rnd01()<p3){
      int e1=rnd(NFREE), e2=rnd(NFREE), e3=rnd(NFREE);
      if(e1==e2||e2==e3||e1==e3) continue;
      int I[3],J[3]; double d[3];
      I[0]=FI[e1];J[0]=FJ[e1];I[1]=FI[e2];J[1]=FJ[e2];I[2]=FI[e3];J[2]=FJ[e3];
      for(int a=0;a<3;a++) d[a]=-2.0*(double)A[I[a]][J[a]];
      double m[3][3];
      for(int a=0;a<3;a++)for(int b=0;b<3;b++) m[a][b]= d[b]*inv[J[a]][I[b]] + (a==b?1.0:0.0);
      double rr = m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1]) - m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0]) + m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0]);
      double nr = fabs(rr);
      if(nr > 1.0 || rnd01() < tab[(int)(nr*(NTAB-1))]){
        for(int a=0;a<3;a++) apply_flip(I[a],J[a]);
        acc+=3; since_recomp+=3;
        if(fabs(detv)>bestdet) copy_to_best();
      }
    } else {
      int e = rnd(NFREE);
      int i=FI[e], j=FJ[e];
      double r = 1.0 - 2.0*(double)A[i][j]*inv[j][i];
      double nr = fabs(r);
      if(nr > 1.0 || rnd01() < tab[(int)(nr*(NTAB-1))]){
        apply_flip(i,j);
        acc++; since_recomp++;
        if(fabs(detv)>bestdet) copy_to_best();
      }
    }
    if(since_recomp>6000){ compute_inv(); since_recomp=0; }
  }
  memcpy(A,bestA,sizeof(A));
  compute_inv();
  descend();
  if(fabs(detv)>bestdet) copy_to_best();
  memcpy(A,bestA,sizeof(A));
  save_mat(A,"best.txt");
  printf("best=%.0f acc=%lld tot=%lld\n",bestdet,acc,tot);
  return 0;
}
