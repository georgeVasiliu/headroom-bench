#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#define N 650
static int Kc[N*N]; static int Kd[N];
static int x[N], g[N]; static long long E;
static int bx[N]; static long long bE;
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline double rndd(){ return (double)(rnd()>>11)*(1.0/9007199254740992.0);}
static void recompute(){
  int i,j; E=0;
  for(j=0;j<N;j++) g[j]=0;
  for(i=0;i<N;i++) for(j=0;j<N;j++) g[j]+=Kc[i*N+j]*x[i];
  for(i=0;i<N;i++) E+=(long long)x[i]*g[i];
}
static void loadx(const char*fn){
  FILE*f=fopen(fn,"rb"); if(!f){printf("nox\n");exit(1);}
  for(int i=0;i<N;i++){char c; fscanf(f,"%c",&c); while(c!='+'&&c!='-') fscanf(f,"%c",&c); x[i]=(c=='+')?1:-1;}
  fclose(f);
}
static void savebest(const char*fn){
  FILE*f=fopen(fn,"wb"); for(int i=0;i<N;i++) fputc(bx[i]==1?'+':'-',f); fputc('\n',f); fclose(f);
}
int main(int argc,char**argv){
  // args: seed iters cycles T0 Tmin initfile outfile
  unsigned long long seed=atoll(argv[1]); long long iters=atoll(argv[2]); int cycles=atoi(argv[3]);
  double T0=atof(argv[4]), Tmin=atof(argv[5]);
  FILE*f=fopen("K.bin","rb"); fread(Kc,sizeof(int),N*N,f); fclose(f);
  // transpose to column-major
  static int T[N*N];
  for(int i=0;i<N;i++)for(int j=0;j<N;j++) T[i*N+j]=Kc[j*N+i];
  memcpy(Kc,T,sizeof(T));
  f=fopen("Kd.bin","rb"); fread(Kd,sizeof(int),N,f); fclose(f);
  rs=seed*2654435761ULL+12345; for(int i=0;i<20;i++) rnd();
  loadx(argv[6]);
  recompute();
  memcpy(bx,x,sizeof(x)); bE=E;
  printf("init E=%lld\n",E); fflush(stdout);
  long long per=iters/cycles;
  for(int c=0;c<cycles;c++){
    double Ts=T0*pow(0.55,c); if(Ts<Tmin) Ts=Tmin;
    double Te=Tmin;
    for(long long it=0;it<per;it++){
      double frac=(double)it/(double)per;
      double Tcur=Ts*pow(Te/Ts,frac);
      if(Tcur<0.02) Tcur=0.02;
      int i=(int)(rnd()%N);
      int xi=x[i];
      int delta=-4*xi*g[i]+4*Kd[i];
      if(delta<=0 || rndd()<exp(-(double)delta/Tcur)){
        E+=delta; int*s2p=&Kc[i*N]; int s2=2*xi;
        for(int j=0;j<N;j++) g[j]-=s2*s2p[j];
        x[i]=-xi;
        if(E<bE){bE=E; memcpy(bx,x,sizeof(x)); savebest(argv[7]);}
      }
    }
    printf("cycle %d Ts=%g E=%lld best=%lld\n",c,Ts,E,bE); fflush(stdout);
    long long Etrack=E; recompute(); if(E!=Etrack) printf("  DRIFT tracked=%lld true=%lld\n",Etrack,E);
    memcpy(x,bx,sizeof(x)); recompute();
  }
  savebest(argv[7]);
  memcpy(x,bx,sizeof(x)); recompute(); printf("FINAL best=%lld recheck=%lld\n",bE,E);
  return 0;
}
