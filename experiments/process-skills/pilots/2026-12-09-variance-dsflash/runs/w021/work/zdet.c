#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 23
typedef __int128 i128;

static int A[N][N];
static double Minv[N][N];
static double W[N][N], I2[N][N];

static unsigned long long s_state;
static inline unsigned long long xr(void){ s_state^=s_state<<13; s_state^=s_state>>7; s_state^=s_state<<17; return s_state; }
static inline double urand(void){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }

static int invert(double *detp){
  for(int i=0;i<N;i++)for(int j=0;j<N;j++){ W[i][j]=(double)A[i][j]; I2[i][j]=(i==j)?1.0:0.0; }
  double det=1.0;
  for(int c=0;c<N;c++){
    int piv=c; double b=fabs(W[c][c]);
    for(int r=c+1;r<N;r++){double v=fabs(W[r][c]); if(v>b){b=v;piv=r;}}
    if(b<1e-6) return 0;
    if(piv!=c){for(int j=0;j<N;j++){double t=W[c][j];W[c][j]=W[piv][j];W[piv][j]=t; t=I2[c][j];I2[c][j]=I2[piv][j];I2[piv][j]=t;} det=-det;}
    double d=W[c][c]; det*=d;
    double rd=1.0/d;
    for(int j=0;j<N;j++){W[c][j]*=rd;I2[c][j]*=rd;}
    for(int r=0;r<N;r++) if(r!=c){double f=W[r][c]; if(f!=0.0){for(int j=0;j<N;j++){W[r][j]-=f*W[c][j];I2[r][j]-=f*I2[c][j];}}}
  }
  memcpy(Minv,I2,sizeof(I2));
  *detp=det;
  return 1;
}

static i128 bareiss(void){
  static i128 M[N][N];
  for(int i=0;i<N;i++)for(int j=0;j<N;j++) M[i][j]=A[i][j];
  i128 prev=1; int sign=1;
  for(int k=0;k<N-1;k++){
    if(M[k][k]==0){int piv=-1;for(int i=k+1;i<N;i++) if(M[i][k]!=0){piv=i;break;} if(piv<0) return 0; for(int j=0;j<N;j++){i128 t=M[k][j];M[k][j]=M[piv][j];M[piv][j]=t;} sign=-sign;}
    for(int i=k+1;i<N;i++)for(int j=k+1;j<N;j++) M[i][j]=(M[i][j]*M[k][k]-M[i][k]*M[k][j])/prev;
    prev=M[k][k];
  }
  return sign*M[N-1][N-1];
}

static long double abs2ld(i128 v){ if(v<0) v=-v; long double r=0; // v positive
  unsigned long long hi = (unsigned long long)(v>>64), lo=(unsigned long long)v;
  r = (long double)hi*18446744073709551616.0L + (long double)lo; return r; }

static i128 gbest = 0;
static int Bmat[N][N];

static void save_best(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=0;i<N;i++){ for(int j=0;j<N;j++){ if(j) fprintf(f," "); fprintf(f,"%d",Bmat[i][j]); } fprintf(f,"\n"); }
  fclose(f);
  FILE*g=fopen("/work/bestval.txt","w");
  unsigned long long hi=(unsigned long long)(gbest>>64), lo=(unsigned long long)gbest;
  fprintf(g,"%llu %llu\n",hi,lo);
  fclose(g);
}

static int descend(double *outdet){
  double det; if(!invert(&det)) return 0;
  int refresh=0;
  for(int iter=0;iter<5000;iter++){
    double bestr=1.0+1e-13; int bi=-1,bj=-1;
    for(int i=0;i<N;i++)for(int j=0;j<N;j++) if(i!=j){
      double r=fabs(1.0-2.0*(double)A[i][j]*Minv[j][i]);
      if(r>bestr){bestr=r;bi=i;bj=j;}
    }
    if(bi<0) break;
    double delta=-2.0*(double)A[bi][bj];
    double denom=1.0+delta*Minv[bj][bi];
    static double col[N], row[N];
    for(int k=0;k<N;k++) col[k]=delta*Minv[k][bi];
    for(int l=0;l<N;l++) row[l]=Minv[bj][l];
    for(int k=0;k<N;k++)for(int l=0;l<N;l++) Minv[k][l]-= col[k]*row[l]/denom;
    det*=denom;
    A[bi][bj]=-A[bi][bj];
    if(++refresh>=20 || fabs(det)<1e-2){ refresh=0; if(!invert(&det)) return 0; }
  }
  *outdet=fabs(det);
  return 1;
}

int main(int argc,char**argv){
  double T = argc>1?atof(argv[1]):30.0;
  s_state = (argc>2?strtoull(argv[2],0,10):1)*2654435761ULL+88172645463325252ULL;
  if(!s_state) s_state=1;
  clock_t t0=clock();
  long long ndesc=0, nimp=0;
  double cur=0;
  for(int i=0;i<N;i++)for(int j=0;j<N;j++) A[i][j] = (i==j)?0:((xr()&1)?1:-1);
  int curmat[N][N];
  int havecur=0;
  while(1){
    double d;
    if(!descend(&d)){
      for(int i=0;i<N;i++)for(int j=0;j<N;j++) A[i][j]=(i==j)?0:((xr()&1)?1:-1);
      havecur=0; continue;
    }
    ndesc++;
    i128 ex = bareiss(); if(ex<0) ex=-ex;
    if(ex>gbest){ gbest=ex; memcpy(Bmat,A,sizeof(A)); save_best(); nimp++;
      long double lv=abs2ld(gbest);
      fprintf(stderr,"[t=%.1f] best %.0Lf desc=%lld\n",(double)(clock()-t0)/CLOCKS_PER_SEC,lv,ndesc);
    }
    if(!havecur || d > cur*0.995){ memcpy(curmat,A,sizeof(A)); cur=d; havecur=1; }
    else { memcpy(A,curmat,sizeof(A)); }
    int k = 1 + (int)(urand()*7);
    if(urand()<0.15){ for(int i=0;i<N;i++)for(int j=0;j<N;j++) A[i][j]=(i==j)?0:((xr()&1)?1:-1); }
    else for(int t=0;t<k;t++){ int i=(int)(urand()*N), j=(int)(urand()*N); if(i!=j) A[i][j]=-A[i][j]; }
    if((double)(clock()-t0)/CLOCKS_PER_SEC > T) break;
  }
  long double lv=abs2ld(gbest);
  printf("BEST %.0Lf  descents=%lld improvements=%lld\n",lv,ndesc,nimp);
  save_best();
  return 0;
}
