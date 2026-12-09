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

static long double abs2ld(i128 v){ if(v<0) v=-v; unsigned long long hi=(unsigned long long)(v>>64), lo=(unsigned long long)v;
  return (long double)hi*18446744073709551616.0L + (long double)lo; }

static i128 gbest = 0;
static int Bmat[N][N];

static void save_best(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=0;i<N;i++){ for(int j=0;j<N;j++){ if(j) fprintf(f," "); fprintf(f,"%d",Bmat[i][j]); } fprintf(f,"\n"); }
  fclose(f);
  FILE*g=fopen("/work/bestval.txt","w");
  fprintf(g,"%llu %llu\n",(unsigned long long)(gbest>>64),(unsigned long long)gbest);
  fclose(g);
}

static void randomize(void){
  for(int i=0;i<N;i++)for(int j=0;j<N;j++) A[i][j]=(i==j)?0:((xr()&1)?1:-1);
}

static inline void apply_flip(int i,int j,double *det){
  double delta=-2.0*(double)A[i][j];
  double denom=1.0+delta*Minv[j][i];
  static double col[N], row[N];
  for(int k=0;k<N;k++) col[k]=delta*Minv[k][i];
  for(int l=0;l<N;l++) row[l]=Minv[j][l];
  for(int k=0;k<N;k++)for(int l=0;l<N;l++) Minv[k][l]-= col[k]*row[l]/denom;
  *det*=denom;
  A[i][j]=-A[i][j];
}

static void record(void){
  i128 ex=bareiss(); if(ex<0) ex=-ex;
  if(ex>gbest){ gbest=ex; memcpy(Bmat,A,sizeof(A)); save_best(); }
}

int main(int argc,char**argv){
  double T = argc>1?atof(argv[1]):30.0;
  int mode = argc>2?atoi(argv[2]):1;
  s_state = (argc>3?strtoull(argv[3],0,10):1)*2654435761ULL+88172645463325252ULL;
  if(!s_state) s_state=1;
  clock_t t0=clock();
  double Ts = argc>4?atof(argv[4]):0.08;
  double Tm = argc>5?atof(argv[5]):0.004;
  double cool = argc>6?atof(argv[6]):0.999995;
  double prand = argc>7?atof(argv[7]):0.05;
  long long nsteps=0;
  if(argc>8){
    FILE*f=fopen(argv[8],"r");
    if(f){ for(int i=0;i<N;i++)for(int j=0;j<N;j++){ if(fscanf(f,"%d",&A[i][j])!=1) A[i][j]=(i==j)?0:1; } fclose(f);
      record();
      fprintf(stderr,"loaded gbest=%.0Lf\n",abs2ld(gbest));
    } else randomize();
  } else randomize();
  double det=0;
  while(!invert(&det)) randomize();
  double Tcur=Ts;
  long long since=0;
  
  while(1){
    if((nsteps&1023)==0){
      double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el>T) break;
    }
    int i=(int)(urand()*N), j=(int)(urand()*N);
    nsteps++;
    if(i==j) continue;
    double a=A[i][j];
    double r=1.0-2.0*a*Minv[j][i];
    double ar=fabs(r);
    int acc;
    if(ar>=1.0) acc=1;
    else acc = (urand() < pow(ar,1.0/Tcur));
    if(!acc) continue;
    double nd=det*r;
    apply_flip(i,j,&det);
    since++;
    if(fabs(det)<1e-3 || (since%400)==0){ if(!invert(&det)){ memcpy(A,Bmat,sizeof(A)); invert(&det); } since=0; }
    if(fabs(det) > (double)abs2ld(gbest)*0.999) record();
    // cooling
    Tcur*=cool;
    if(Tcur<Tm){
      // reheat from best
      if(urand()<prand) randomize(); else memcpy(A,Bmat,sizeof(A));
      int k=1+(int)(urand()*8);
      for(int t=0;t<k;t++){int x=(int)(urand()*N),y=(int)(urand()*N); if(x!=y) A[x][y]=-A[x][y];}
      if(!invert(&det)) randomize(), invert(&det);
      Tcur=Ts;
    }
  }
  printf("BEST %.0Lf steps=%lld\n",abs2ld(gbest),nsteps);
  save_best();
  return 0;
}
