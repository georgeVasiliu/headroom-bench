#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

#define MAXN 40
static int n;
static int M[MAXN][MAXN];
static double Ainv[MAXN][MAXN];
static double logdet;
static int tabu[MAXN][MAXN];

static int gauss_inv(double A[MAXN][MAXN], int nn, double *ld) {
  static double B[MAXN][2*MAXN];
  for (int i=0;i<nn;i++) for (int j=0;j<nn;j++){ B[i][j]=A[i][j]; B[i][nn+j]=(i==j)?1.0:0.0; }
  double s=0;
  for (int c=0;c<nn;c++){
    int p=c; double bst=fabs(B[c][c]);
    for (int r=c+1;r<nn;r++){ double v=fabs(B[r][c]); if(v>bst){bst=v;p=r;} }
    if (bst<1e-13) return 0;
    if (p!=c) for (int j=0;j<2*nn;j++){ double t=B[c][j]; B[c][j]=B[p][j]; B[p][j]=t; }
    double d=B[c][c]; s+=log(fabs(d));
    for (int j=0;j<2*nn;j++) B[c][j]/=d;
    for (int r=0;r<nn;r++) if (r!=c){ double f=B[r][c]; if (f!=0.0) for(int j=0;j<2*nn;j++) B[r][j]-=f*B[c][j]; }
  }
  for (int i=0;i<nn;i++) for(int j=0;j<nn;j++) A[i][j]=B[i][nn+j];
  *ld=s; return 1;
}

static void exact_det_str(char *out, int *isneg) {
  static __int128 A[MAXN][MAXN];
  int nn=n;
  for (int i=0;i<nn;i++) for (int j=0;j<nn;j++) A[i][j]=M[i][j];
  __int128 sign=1, prev=1;
  for (int k=0;k<nn-1;k++){
    if (A[k][k]==0){
      int piv=-1;
      for(int i=k+1;i<nn;i++) if(A[i][k]!=0){piv=i;break;}
      if(piv<0){ strcpy(out,"0"); *isneg=0; return; }
      for(int j=0;j<nn;j++){ __int128 t=A[k][j]; A[k][j]=A[piv][j]; A[piv][j]=t; }
      sign=-sign;
    }
    __int128 mk=A[k][k];
    for(int i=k+1;i<nn;i++){
      __int128 mik=A[i][k];
      for(int j=k+1;j<nn;j++) A[i][j]=(A[i][j]*mk - mik*A[k][j])/prev;
    }
    prev=mk;
  }
  __int128 d=sign*A[nn-1][nn-1];
  int neg=0;
  if (d<0){ neg=1; d=-d; }
  char buf[64]; int p=0;
  if (d==0) buf[p++]='0';
  else { char tmp[64]; int q=0; while(d>0){ tmp[q++]='0'+(int)(d%10); d/=10; } while(q>0) buf[p++]=tmp[--q]; }
  buf[p]=0; strcpy(out,buf); *isneg=neg;
}

static void rebuild_inv(void){
  static double A[MAXN][MAXN];
  for(int i=0;i<n;i++) for(int j=0;j<n;j++) A[i][j]=(double)M[i][j];
  if(!gauss_inv(A,n,&logdet)) logdet=-1e300;
  for(int i=0;i<n;i++) for(int j=0;j<n;j++) Ainv[i][j]=A[i][j];
}

static double apply_move(int i,int j){
  double d = -2.0*M[i][j];
  double r = 1 + d*Ainv[j][i];
  static double col[MAXN], row[MAXN];
  for(int a=0;a<n;a++) col[a]=Ainv[a][i];
  for(int b=0;b<n;b++) row[b]=Ainv[j][b];
  double inv=1.0/r;
  for(int a=0;a<n;a++){ double ca=d*col[a]*inv; for(int b=0;b<n;b++) Ainv[a][b]-=ca*row[b]; }
  M[i][j] += (int)d;
  logdet += log(fabs(r));
  return r;
}

static double best_global;
static int bestM[MAXN][MAXN];

static void save_best(void){
  for(int i=0;i<n;i++) for(int j=0;j<n;j++) bestM[i][j]=M[i][j];
  best_global=logdet;
}

int main(int argc,char**argv){
  n=atoi(argv[1]);
  unsigned long long seed=strtoull(argv[2],0,10);
  int restarts=atoi(argv[3]);
  int iters=atoi(argv[4]);
  int tenure=argc>5?atoi(argv[5]):9;
  int dbl=argc>6?atoi(argv[6]):1;   /* include double flips */
  const char *outfile = argc>7?argv[7]:"best.txt";
  best_global=-1e300;
  for(int i=0;i<n;i++) for(int j=0;j<n;j++) bestM[i][j]=0;
  for(int r=0;r<restarts;r++){
    unsigned long long st = (seed + 1000003ULL*(unsigned long long)r)*6364136223846793005ULL + 1442695040888963407ULL;
    if(st==0) st=88172645463325252ULL;
    for(int i=0;i<n;i++) for(int j=0;j<n;j++){
      if(i==j) M[i][j]=0;
      else if(i==0||j==0) M[i][j]=1;
      else { st^=st<<13; st^=st>>7; st^=st<<17; M[i][j] = (st&1)?1:-1; }
    }
    rebuild_inv();
    if(logdet<-1e299) continue;
    if(logdet>best_global) save_best();
    memset(tabu,0,sizeof(tabu));
    double bestlocal=logdet;
    for(int it=0;it<iters;it++){
      double bestgain=-1e18; int bi=-1,bj=-1,bk=0;
      for(int i=1;i<n;i++) for(int j=1;j<n;j++){
        if(i==j) continue;
        double d=-2.0*M[i][j];
        double rr=1+d*Ainv[j][i];
        if(fabs(rr)<1e-9) continue;
        double g=log(fabs(rr));
        if(tabu[i][j]>it && logdet+g<bestlocal-1e-12) continue;
        if(g>bestgain){ bestgain=g; bi=i; bj=j; bk=0; }
        if(dbl){
          /* double flip: (i,j) and (j,i) */
          double d2=-2.0*M[j][i];
          double rr2=1+d2*(Ainv[i][j] - d*Ainv[i][i]*Ainv[j][j]/rr);
          if(fabs(rr2)>1e-9){
            double g2=g+log(fabs(rr2));
            if(!(tabu[j][i]>it && logdet+g2<bestlocal-1e-12)){
              if(g2>bestgain){ bestgain=g2; bi=i; bj=j; bk=1; }
            }
          }
        }
      }
      if(bi<0) break;
      if(bk){
        apply_move(bi,bj); apply_move(bj,bi);
        tabu[bi][bj]=it+tenure; tabu[bj][bi]=it+tenure;
      } else {
        apply_move(bi,bj);
        tabu[bi][bj]=it+tenure;
      }
      if(logdet>bestlocal+1e-12){ bestlocal=logdet; if(logdet>best_global+1e-12){ save_best(); } }
      if((it&127)==0){ rebuild_inv(); if(logdet<-1e299) break; }
    }
  }
  for(int i=0;i<n;i++) for(int j=0;j<n;j++) M[i][j]=bestM[i][j];
  char ds[64]; int neg; exact_det_str(ds,&neg);
  printf("n=%d best logdet=%.6f exact=%s%s\n",n,best_global,neg?"-":"",ds);
  FILE *f=fopen(outfile,"w");
  for(int i=0;i<n;i++){ for(int j=0;j<n;j++) fprintf(f,"%s%d",j?" ":"",M[i][j]); fprintf(f,"\n"); }
  fclose(f);
  return 0;
}
