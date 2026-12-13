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
static double best_global;
static int bestM[MAXN][MAXN];

static unsigned long long rngstate;
static inline unsigned long long rnd(void){
  rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate;
}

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

static void exact_det_str(char *out) {
  static __int128 A[MAXN][MAXN];
  int nn=n;
  for (int i=0;i<nn;i++) for (int j=0;j<nn;j++) A[i][j]=bestM[i][j];
  __int128 sign=1, prev=1;
  for (int k=0;k<nn-1;k++){
    if (A[k][k]==0){
      int piv=-1;
      for(int i=k+1;i<nn;i++) if(A[i][k]!=0){piv=i;break;}
      if(piv<0){ strcpy(out,"0"); return; }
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
  if (d<0) d=-d;
  char buf[64]; int p=0;
  if (d==0) buf[p++]='0';
  else { char tmp[64]; int q=0; while(d>0){ tmp[q++]='0'+(int)(d%10); d/=10; } while(q>0) buf[p++]=tmp[--q]; }
  buf[p]=0; strcpy(out,buf);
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

static void save_best(void){
  for(int i=0;i<n;i++) for(int j=0;j<n;j++) bestM[i][j]=M[i][j];
  best_global=logdet;
}

static void load_seed(const char*fn){
  FILE*f=fopen(fn,"r");
  if(!f) return;
  int i=0,j=0,x;
  while(fscanf(f,"%d",&x)==1){
    if(i<n&&j<n) M[i][j]=x;
    j++; if(j==n){j=0;i++;}
  }
  fclose(f);
  /* renormalize: row0 and col0 to all +1 (i!=0) */
  for(int j=1;j<n;j++) if(M[0][j]!=1){ for(int r=0;r<n;r++) M[r][j]=-M[r][j]; }
  for(int i=1;i<n;i++) if(M[i][0]!=1){ for(int c=0;c<n;c++) M[i][c]=-M[i][c]; }
  for(int i=0;i<n;i++) M[i][i]=0;
}

int main(int argc,char**argv){
  n=atoi(argv[1]);
  unsigned long long seed=strtoull(argv[2],0,10);
  int restarts=atoi(argv[3]);
  int iters=atoi(argv[4]);
  double T0=atof(argv[5]);
  double T1=atof(argv[6]);
  const char*seedfile = argc>7?argv[7]:"";
  const char*outfile = argc>8?argv[8]:"best.txt";
  best_global=-1e300;
  for(int i=0;i<n;i++) for(int j=0;j<n;j++) bestM[i][j]=0;
  rngstate = seed*6364136223846793005ULL + 1442695040888963407ULL;
  if(rngstate==0) rngstate=88172645463325252ULL;
  for(int r=0;r<restarts;r++){
    int useSeed = (r==0 && seedfile[0]);
    if(useSeed) load_seed(seedfile);
    else{
      for(int i=0;i<n;i++) for(int j=0;j<n;j++){
        if(i==j) M[i][j]=0;
        else if(i==0||j==0) M[i][j]=1;
        else M[i][j]=(rnd()&1)?1:-1;
      }
    }
    rebuild_inv();
    if(logdet<-1e299) continue;
    if(logdet>best_global) save_best();
    double bestlocal=logdet;
    int nf = n-1;
    for(int it=0;it<iters;it++){
      double T = T0*pow(T1/T0,(double)it/(double)iters);
      int i = 1 + (int)(rnd()%nf), j = 1 + (int)(rnd()%nf);
      if(i==j) continue;
      double d=-2.0*M[i][j];
      double rr=1+d*Ainv[j][i];
      double g = log(fabs(rr));
      int doDouble = 0;
      if(rnd()&1){ /* try double move */
        double d2=-2.0*M[j][i];
        double rr2=1+d2*(Ainv[i][j]-d*Ainv[i][i]*Ainv[j][j]/rr);
        if(fabs(rr2)>1e-9 && log(fabs(rr2))>-0.5) { doDouble=1; g = g+log(fabs(rr2)); }
      }
      if(fabs(rr)<1e-9) continue;
      if(g>0 || (rnd()%1000000)/1000000.0 < exp(g/T)){
        if(doDouble){ apply_move(i,j); apply_move(j,i); }
        else apply_move(i,j);
        if(logdet>bestlocal){ bestlocal=logdet; if(logdet>best_global){ save_best(); } }
      }
      if((it&1023)==0){ rebuild_inv(); if(logdet<-1e299) break; }
    }
  }
  char ds[64]; exact_det_str(ds);
  printf("n=%d best logdet=%.6f exact=%s\n",n,best_global,ds);
  FILE *f=fopen(outfile,"w");
  for(int i=0;i<n;i++){ for(int j=0;j<n;j++) fprintf(f,"%s%d",j?" ":"",bestM[i][j]); fprintf(f,"\n"); }
  fclose(f);
  return 0;
}
